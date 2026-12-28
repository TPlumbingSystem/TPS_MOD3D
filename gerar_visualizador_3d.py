"""Gera o visualizador 3D interativo (HTML autonomo, Plotly) do "cubao"
estilizado -- topografia real + 5 formacoes sedimentares drapeadas + deposito
quaternario + sill/dique -- pra visualizacao publico/didatica, sem apego
cientifico (o modelo fino de verdade continua em exports/meshes/, gerado
pelo GemPy). Tem uma ferramenta de corte (2 eixos, Leste-Oeste e Norte-Sul,
com slider) que remove a parte do bloco alem do plano de corte, expondo a
sequencia estratigrafica internamente -- like "picture cutaway" 3D). Roda
offline, sem servidor -- so abrir o .html no navegador.

Uso:
    python visualizacao_web/gerar_visualizador_3d.py

Gera:
    visualizacao_web/viewer_3d_taio.html
"""
import base64
import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from rasterio.transform import from_bounds
from rasterio.warp import reproject, Resampling
from scipy.interpolate import griddata, LinearNDInterpolator, NearestNDInterpolator
from scipy.spatial import Delaunay
from shapely.geometry import Point, box
from shapely.prepared import prep

# TPS_MOD3D (identidade nova) -- roda de dentro de 4_GIT_TPS/mod3d/, mas os
# dados de origem continuam nas pastas originais do projeto (1_Modelo_3D_Taio,
# 2_Banco_de_Dados), so o caminho relativo muda pra sair daqui.
MESTRADO = Path(__file__).parent.parent.parent
BASE = MESTRADO / "1_Modelo_3D_Taio"
TOPO_NPY = BASE / "dados_entrada" / "topografia_drone" / "topografia_xyz.npy"
SATELITE_CACHE_DIR = BASE / "dados_entrada" / "satelite_esri"
SATELITE_CACHE_NPY = SATELITE_CACHE_DIR / "satelite_utm.npy"
SATELITE_RESOLUCAO = 2000  # resolucao (pixels/eixo) do raster UTM cacheado -- so precisa cobrir
# bem a grade de render (RESOLUCAO_GRID_TOPO no web, RESOLUCAO no Blender), nao precisa exceder
# muito a resolucao real da imagem de satelite (o cache e compartilhado pelos dois pipelines).
SATELITE_ZOOM = 17  # nivel de zoom das tiles Esri World Imagery -- 17 = boa nitidez pro Blender
# (mesh mais fina, RESOLUCAO=500 em 04_exportar_topografia_para_blender.py); pro visualizador web
# (grade de corte bem mais grossa, 63x63) o zoom real quase nao importa, a grade que limita.
# litologia_processada.shp (ETL: 2_Banco_de_Dados/scripts_etl/processar_litologia_atualizada.py)
# substitui o mapa geologico real (CPRM) + o poligon_intrusiva.shp antigo --
# um shp so, com sill/dique redigitalizados (coluna "formacao") e as 6
# formacoes sedimentares (coluna "tipo" == "sedimentar"/"intrusiva").
LITOLOGIA_ATUALIZADA = MESTRADO / "2_Banco_de_Dados" / "dados_base" / "litologia_processada.shp"
PONTOS_CAMPO_GPKG = (
    MESTRADO / "2_Banco_de_Dados" / "Unificação" / "GPKG_Novos" / "pontos_unificados_completo.gpkg"
)
GEOQUIMICA_CSV = MESTRADO / "2_Banco_de_Dados" / "QMC_TAIO_TODOS" / "geoquimica_dashboard.csv"
COR_TI_ALTO = "#E67E22"
COR_TI_BAIXO = "#2E86C1"
LOGO_PATH = Path(__file__).parent / "assets" / "logo_taio.png"
OUT_HTML = Path(__file__).parent / "viewer_3d_taio.html"

# identidade visual GS Tech (marca do usuario, aplicada por cima do produto --
# nao mexe em nada do modelo/dados) -- mesma paleta usada em
# ../visualizacao_web/gerar_secao_interativa.py, manter as duas em sincronia.
MARCA_ROXO_ESCURO = "#0C2945"  # nova identidade TAIO -- fundo secundario (era roxo escuro)
MARCA_ROXO = "#13BBE6"  # Signal Cyan -- destaque da interface (vermelho Magma Red so p/ intrusoes)
MARCA_NAVY = "#071729"  # nova identidade TAIO -- fundo principal
MARCA_CINZA_CLARO = "#F1F5F9"  # nova identidade TAIO
MARCA_FONTE = "Montserrat, Arial, sans-serif"


def logo_base64():
    if not LOGO_PATH.exists():
        return None
    return base64.b64encode(LOGO_PATH.read_bytes()).decode("ascii")

RESOLUCAO_GRID_TOPO = 63  # pontos por eixo, so para o render (nao afeta o GemPy) -- baixado de 250, depois 110/95/80/75/70.
# Caiu mais quando a trace de satelite (Esri) foi adicionada -- ela duplica x/y/z/surfacecolor da
# grade (mais uma "topografia" inteira, por frame de corte), estourando o limite de 100MB de novo.
# Precisou cair mais quando a ferramenta de corte ganhou 4 modos (2 eixos x 2 direcoes, ver
# MODOS_CORTE) -- cada frame de corte carrega o estado inteiro (topografia+camadas+corpos+
# decalques), entao 4 modos x N_CORTE posicoes multiplica o arquivo rapido; sem baixar a
# resolucao/densidade dos decalques o HTML passava de 100MB (limite do GitHub sem LFS).
# pra 110 quando a ferramenta de corte (frames por posicao) fez o HTML passar de 400MB
import sys as _sys_itx; _sys_itx.path.insert(0, str(Path(__file__).parent))
import intrusivas as itx  # classes das intrusivas (corpo + Alto/Baixo-Ti)
import modelo_camadas as MC  # espessura variavel + rejeito das falhas (mesmo modelo da Secao 2D livre; ver o docstring do modulo)
EXAGERO_Z = 3.0  # fator de exagero vertical (relevo real e sutil frente a area horizontal)
BASE_Z_ABSOLUTA = -600.0  # piso do "cubao" -- mesma cota usada em ../scripts/06_gerar_solidos_estilizados_cubao.py
COR_SILL, COR_DIQUE = "#49B18C", "#AFEC7C"  # paleta do mapa geologico (soleira teal, dique verde claro)
ESPESSURA_MINIMA_SILL = 27.0  # espessura minima do sill (m) -- mediana real medida em campo (ver
# CLAUDE.md/05_gerar_solidos_visualizacao.py). So entra em jogo onde a superficie da Serra Alta
# (base "real" do sill, ver elevacao_serra_alta) fica mais rasa que isso -- evita solido
# degenerado (quase zero ou invertido) perto de onde o sill aflora/a Serra Alta ja teria sido
# erodida junto.
PASSO_DENSIFICACAO = 60.0  # mesma de ../scripts/06_gerar_solidos_estilizados_cubao.py -- so
# pro CORPO SOLIDO do sill/dique (construir_solido), mantido fino de proposito: e o dado
# cientifico mais importante sempre visivel. NAO usar pro decalque (ver PASSO_DENSIFICACAO_DECAL).
PASSO_DENSIFICACAO_DECAL = 100.0  # contorno do decalque geologico (so cor/aparencia, nao a forma
# real do corpo) -- mais grosso que PASSO_DENSIFICACAO de proposito, e o maior custo restante
# por frame de corte (ver historico de reducao de tamanho no CLAUDE.md).
PASSO_INTERIOR_DECAL = 2100.0  # grade de pontos internos pros decalques geologicos (evita
# facetas gigantes/chapadas em poligonos grandes -- ver triangular_interior). Mesma ordem
# de grandeza da resolucao da grade da topografia, sem exagerar o numero de triangulos.

# ferramenta de corte: 2 eixos (Leste-Oeste corta em X, Norte-Sul corta em Y),
# cada um com N_CORTE posicoes indo de "quase tudo cortado" ate "sem corte"
# (posicao final = modelo inteiro, igual a versao sem corte). Reaproveita a
# grade regular da topografia -- cortar e so fatiar linhas/colunas, e como
# "paredes_caixa" ja desenha a sequencia estratigrafica inteira em qualquer
# borda da grade, a nova borda cortada vira automaticamente a face exposta
# (corte reto mostrando as camadas por dentro).
N_CORTE = 9  # 13 -> 9 -> 5 -> 9 (12/08/2026) -- o 404 que causou a reducao pra 5 era um erro de
# URL de teste (faltava /visualizacao_web/ no caminho, nao um limite real do Pages), entao
# voltou pra 9 posicoes pra dar um intervalo mais fino no slider de corte.
J_MIN_CORTE = 12  # minimo de colunas/linhas mantidas (evita um bloco degenerado no extremo)

# 5 formacoes sedimentares REAIS (Bacia do Parana, Grupo Guata/Passa Dois),
# drapeadas no relevo (profundidade abaixo da superficie real, em metros --
# NAO cota absoluta), mais nova (topo) -> mais antiga (base). Espessuras da
# literatura (busca em 01/08/2026): Rio Bonito ate 269m (poco 1-BN-1-SC,
# Barra Nova/SC), Palermo ~100m (ESTIMATIVA -- nao confirmada, checar
# Loureiro 2024 ou tese de cartografia de Alfredo Wagner/SC), Irati 40-70m
# (uso 55m, membro Taquaral+Assistencia), Serra Alta 52-100m na borda leste
# (uso 80m, SC tende ao valor mais alto), Teresina 300-400m na borda leste
# (uso 350m -- bate com a regiao de Taio). Mesmos valores/cores do script
# bpy do Blender (../blender/visualizacao_publico/scripts_bpy/montar_cena_teste.py).
NOMES_CAMADAS = ["Teresina", "Serra Alta", "Irati", "Palermo", "Rio Bonito"]
CORES_CAMADAS = ["#F8B6A0", "#FB8D74", "#C8625D", "#FF7757", "#E3644F"]  # paleta do mapa geologico (Teresina, Serra Alta, Irati, Palermo, Rio Bonito)
PROFUNDIDADE_CAMADAS = [0.0, 350.0, 430.0, 485.0, 585.0, 854.0]

# pontos de campo (catalogo unificado, ver PONTOS_CAMPO_GPKG) -- coloridos pela
# mesma paleta das formacoes/sill/dique quando a litologia_padronizada bate com
# uma delas; cinza neutro pro resto (encaixante generico/indefinido).
CORES_LITOLOGIA_CAMPO = {
    "sill_diabasio": COR_SILL, "sill_diabasio_cprm": COR_SILL,
    "dique": COR_DIQUE, "dique_cprm": COR_DIQUE,
    "encaixante_teresina": CORES_CAMADAS[0], "encaixante_serra_alta": CORES_CAMADAS[1],
    "encaixante_irati": CORES_CAMADAS[2], "encaixante_palermo": CORES_CAMADAS[3],
    "encaixante_rio_bonito": CORES_CAMADAS[4],
}
COR_LITOLOGIA_PADRAO = "#999999"  # encaixante_sedimentar generico / indefinido / outros

# trend regional: plano BRUTO ajustado direto aos pontos reais de contato
# Teresina/Serra Alta (CPRM, n=627 -- o contato mais denso em dado, ver
# ../../2_Banco_de_Dados/scripts_etl/calcular_trend_regional_camadas.py).
# Usamos o plano bruto (nao o residuo pos-remocao da tendencia do relevo --
# esse residuo, ~0.85 grau, e menor que a espessura da Teresina e nunca
# afloraria outra formacao) porque ele reproduz a elevacao REAL onde o
# contato aflora, que e exatamente o que decide onde a erosao expoe as
# formacoes mais antigas -- assume mergulho paralelo (mesma inclinacao)
# pros outros 3 contatos, que nao tem dado denso o bastante individualmente.
TREND_A, TREND_B = 0.01034, -0.00025
TREND_X0, TREND_Y0 = 592300.0, 7015058.8
Z_REF_TILT = 1053.5  # ancora o plano em boundary(prof=350) = 703.5 (media real do contato)


DADOS_MC = MC.carregar(Path(__file__).parent / "modelo_camadas_dados.json")
FALTAS_MC = MC.agrupar_faltas(DADOS_MC)
REJEITO_3D = DADOS_MC["par"]["rejeito_padrao"]   # m -- rejeito HIPOTETICO das falhas da CPRM (nao existe rejeito medido)
_CACHE_CONTATOS = {}


def cota_contato(m, x, y, elevacao_fn):
    """Cota (Z) do contato m num ponto: plano regional + espessura variavel + rejeito das falhas, limitada pelo relevo
    (modelo_camadas.contatos -- o mesmo calculo da Secao 2D livre). m = 0 relevo ... 5 base do Rio Bonito."""
    chave = (m, float(x), float(y))
    v = _CACHE_CONTATOS.get(chave)
    if v is None:
        z = float(elevacao_fn(x, y))
        tilt = Z_REF_TILT + TREND_A * (x - TREND_X0) + TREND_B * (y - TREND_Y0)
        v = float(MC.contatos(x, y, z, tilt, PROFUNDIDADE_CAMADAS, NOMES_CAMADAS, DADOS_MC, rej=REJEITO_3D, faltas=FALTAS_MC)[m])
        _CACHE_CONTATOS[chave] = v
    return v


_CACHE_HMIN = {}


def h_minimo_poligono(geom, elevacao_fn, passo=100.0):
    """Menor cota do relevo RELATIVA AO PLANO regional (h = z - plano) dentro e no contorno do poligono de uma soleira.
    Uma soleira paralela ao acamamento precisa alcancar pelo menos esse nivel para aflorar em todo o poligono:
    base da lamina = plano + h_min (espessura minima, NAO medida). Mesmo calculo da Secao 2D livre (gerar_secao_livre.h_minimo_poligonos)."""
    chave = geom.wkb
    if chave in _CACHE_HMIN:
        return _CACHE_HMIN[chave]
    from shapely import contains_xy
    x0, y0, x1, y1 = geom.bounds
    gx, gy = np.meshgrid(np.arange(x0, x1 + passo, passo), np.arange(y0, y1 + passo, passo))
    dentro = contains_xy(geom, gx, gy)
    partes = [geom] if geom.geom_type == "Polygon" else list(geom.geoms)
    px = list(gx[dentro]) + [c[0] for p in partes for r in [p.exterior, *p.interiors] for c in r.coords]
    py = list(gy[dentro]) + [c[1] for p in partes for r in [p.exterior, *p.interiors] for c in r.coords]
    h = min(float(elevacao_fn(x, y)) - (Z_REF_TILT + TREND_A * (x - TREND_X0) + TREND_B * (y - TREND_Y0)) for x, y in zip(px, py))
    _CACHE_HMIN[chave] = h
    return h


def base_lamina(h_min, x, y, elevacao_fn):
    """Base da soleira (lamina paralela ao acamamento, deslocada pelas falhas), nunca abaixo do topo do Irati."""
    plano = Z_REF_TILT + TREND_A * (x - TREND_X0) + TREND_B * (y - TREND_Y0)
    des = float(MC.deslocamento(x, y, DADOS_MC, REJEITO_3D, faltas=FALTAS_MC))
    return max(plano + h_min - des, cota_contato(2, x, y, elevacao_fn))


def elevacao_fundo_bloco(x, y, elevacao_fn):
    """Cota (Z) do piso do bloco (base da ultima camada) num ponto: o mesmo contato 5 de grid_contatos.
    Os diques descem ate aqui e nao passam do bloco."""
    return cota_contato(5, x, y, elevacao_fn)


def elevacao_topo_irati(x, y, elevacao_fn):
    """Cota (Z) do topo da Irati (contato 2, a camada logo abaixo da Serra Alta): limite inferior das
    soleiras, que ocupam a Serra Alta inteira e nao passam para a Irati. Mesmo contato de grid_contatos[2]."""
    return cota_contato(2, x, y, elevacao_fn)


def elevacao_serra_alta(x, y, elevacao_fn):
    """Cota (Z) do topo da formacao Serra Alta num ponto (x,y) -- mesmo contato 1 de grid_contatos, avaliado
    pontualmente em vez de numa grade."""
    return cota_contato(1, x, y, elevacao_fn)

# deposito quaternario (aluviao de vale): usa a cota real do terreno como
# proxy -- so aparece onde o relevo fica abaixo do limiar (~10% mais baixo
# da area, coerente com fundo de vale). Mesmo limiar do script bpy do Blender.
QUATERNARIO_LIMIAR_REAL = 450.0
QUATERNARIO_ESPESSURA_REAL = 30.0
COR_QUATERNARIO = "#FFFBC2"

# paleta hipsometrica customizada (baixo -> alto), mesma de
# ../scripts/04_exportar_topografia_para_blender.py
CORES_HIPSOMETRICAS = ["#4F9AA8", "#9FC1A3", "#D8C88C", "#C6924A", "#A66A2C"]  # rampa invertida
# (10/08/2026) -- baixo->alto agora vai de azul/verde pra marrom (era o oposto)
COLORSCALE_HIPSOMETRICO = [[i / (len(CORES_HIPSOMETRICAS) - 1), cor] for i, cor in enumerate(CORES_HIPSOMETRICAS)]

# mapa geologico REAL (CPRM) drapeado no terreno como "decalque" vetorial
# (poligono real triangulado + elevacao real em cada vertice, ver
# construir_decal_cortado) -- NAO mais uma classificacao por grade
# (surfacecolor): numa grade grosseira (110x110, baixada por causa do
# tamanho do arquivo) os poligonos ficavam pixelados e corpos finos como
# dique sumiam/ficavam "falhados" (a malha so pega uma amostra a cada
# ~200-300m, mais largo que muitos diques). O decalque usa o poligono real
# entao fica nitido em qualquer largura. Poligonos ja dissolvidos/recortados
# em ../../2_Banco_de_Dados/scripts_etl/exportar_poligonos_cprm.py. Mesma
# paleta das camadas (+ Serra Geral/aluviao/outros/sill+dique novos --
# K_TPS_SILL/K_TPS_DIQUE, mesma cor dos corpos solidos do cubao).
ORDEM_FORMACOES = NOMES_CAMADAS + ["Depósito quaternário"] + itx.ROTULOS
CORES_FORMACOES = CORES_CAMADAS + [COR_QUATERNARIO] + itx.CORES
CORES_FORMACOES_MAPA = dict(zip(ORDEM_FORMACOES, CORES_FORMACOES))
OFFSET_DECAL_Z = 3.0  # decalque um pouco acima do terreno, evita z-fighting

N_CAMADAS = len(PROFUNDIDADE_CAMADAS) - 1
CHAVES_GEO = [f"geo_{nome}" for nome in ORDEM_FORMACOES]
# topografia (trace 0) + camadas + quaternario + sill/dique + decalques
# geologicos -- todos regenerados por estado de corte.
ORDEM_TRACES_RESTO = (
    [chave for k in range(N_CAMADAS) for chave in (f"camada_{k}_parede", f"camada_{k}_fundo")]
    + ["quaternario_topo", "quaternario_fundo"] + itx.CHAVES + CHAVES_GEO + ["topografia_satelite"]
    + ["membro_rb1", "membro_rb2", "membro_ir"]   # linhas dos membros do Rio Bonito (2 contatos) e do Irati (1), nas bordas/faces de corte
)


def paredes_caixa(grid_x, grid_y, grid_z_topo, grid_z_base):
    """Constroi as 4 paredes verticais do perimetro da grade, do topo
    (grid_z_topo) ate a base (grid_z_base) -- os dois podem ser uma grade
    cheia (drapeada, ex.: relevo) ou uma grade constante (np.full_like) pra
    uma cota plana. Quando a grade foi cortada (fatiada), a borda cortada
    tambem vira uma "parede" aqui -- e exatamente a face do corte."""
    lados = [
        (grid_x[0, :], grid_y[0, :], grid_z_topo[0, :], grid_z_base[0, :]),
        (grid_x[-1, :], grid_y[-1, :], grid_z_topo[-1, :], grid_z_base[-1, :]),
        (grid_x[:, 0], grid_y[:, 0], grid_z_topo[:, 0], grid_z_base[:, 0]),
        (grid_x[:, -1], grid_y[:, -1], grid_z_topo[:, -1], grid_z_base[:, -1]),
    ]
    todos_x, todos_y, todos_z, todos_i, todos_j, todos_k = [], [], [], [], [], []
    offset = 0
    for lx, ly, lz_topo, lz_base in lados:
        n = len(lx)
        xs = np.concatenate([lx, lx])
        ys = np.concatenate([ly, ly])
        zs = np.concatenate([lz_topo, lz_base])
        for idx in range(n - 1):
            t0, t1, b0, b1 = idx, idx + 1, idx + n, idx + n + 1
            todos_i += [offset + t0, offset + t1]
            todos_j += [offset + t1, offset + b1]
            todos_k += [offset + b0, offset + b0]
        todos_x.append(xs); todos_y.append(ys); todos_z.append(zs)
        offset += 2 * n
    return (
        np.concatenate(todos_x), np.concatenate(todos_y), np.concatenate(todos_z),
        np.array(todos_i), np.array(todos_j), np.array(todos_k),
    )


def montar_elevador(xyz):
    linear = LinearNDInterpolator(xyz[:, :2], xyz[:, 2])
    nearest = NearestNDInterpolator(xyz[:, :2], xyz[:, 2])

    def elevacao(x, y):
        z = linear(x, y)
        if np.isnan(z):
            z = nearest(x, y)
        return float(z)

    return elevacao


def obter_satelite_utm(xmin, ymin, xmax, ymax):
    """Busca (ou le do cache local) uma imagem de satelite Esri World Imagery
    cobrindo a extensao do modelo, ja reprojetada pra UTM (EPSG:31982) --
    PLACEHOLDER ate o usuario ter um ortomosaico proprio de drone (precisao
    ~1m). A busca+reprojecao demora cerca de 1 min (rede) -- cacheada em
    SATELITE_CACHE_NPY; apagar esse arquivo forca buscar de novo (ex.: se
    trocar de zoom ou quiser atualizar a imagem)."""
    if SATELITE_CACHE_NPY.exists():
        return np.load(SATELITE_CACHE_NPY)

    import contextily as ctx

    print("Baixando imagem de satelite Esri World Imagery (~1 min, sera cacheada)...")
    gdf = gpd.GeoDataFrame(geometry=[box(xmin, ymin, xmax, ymax)], crs="EPSG:31982")
    w, s, e, n = gdf.to_crs("EPSG:4326").total_bounds
    img, ext = ctx.bounds2img(
        w, s, e, n, ll=True, zoom=SATELITE_ZOOM, source=ctx.providers.Esri.WorldImagery, n_connections=8,
    )
    src_transform = from_bounds(ext[0], ext[2], ext[1], ext[3], img.shape[1], img.shape[0])
    dst_transform = from_bounds(xmin, ymin, xmax, ymax, SATELITE_RESOLUCAO, SATELITE_RESOLUCAO)
    dst = np.zeros((3, SATELITE_RESOLUCAO, SATELITE_RESOLUCAO), dtype=np.uint8)
    reproject(
        source=np.moveaxis(img[:, :, :3], -1, 0), destination=dst,
        src_transform=src_transform, src_crs="EPSG:3857",
        dst_transform=dst_transform, dst_crs="EPSG:31982",
        resampling=Resampling.bilinear,
    )
    SATELITE_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.save(SATELITE_CACHE_NPY, dst)
    return dst


def amostrar_satelite_rgb(raster_rgb, grid_x, grid_y, xmin, ymin, xmax, ymax):
    """Amostra (nearest, o raster ja foi reamostrado bilinear na reprojecao)
    a cor RGB do raster de satelite em cada ponto (x,y) da grade de render."""
    _, h, w = raster_rgb.shape
    col = np.clip(((grid_x - xmin) / (xmax - xmin) * (w - 1)).astype(int), 0, w - 1)
    row = np.clip(((ymax - grid_y) / (ymax - ymin) * (h - 1)).astype(int), 0, h - 1)
    return raster_rgb[0, row, col], raster_rgb[1, row, col], raster_rgb[2, row, col]


def densificar_contorno(poligono, passo: float):
    linha = poligono.exterior
    comprimento = linha.length
    n = max(int(comprimento // passo), 3)
    return [linha.interpolate(d).coords[0][:2] for d in np.linspace(0, comprimento, n, endpoint=False)]


def triangular_interior(poligono, passo: float, passo_interior: float = None, nos=None):
    """Triangula o interior do poligono. So os pontos do contorno (padrao)
    deixa poligonos grandes com poucos triangulos enormes e chapados (o
    Delaunay so tem os pontos da borda pra trabalhar) -- passo_interior
    adiciona uma grade de pontos por dentro tambem, pra o drapeado
    acompanhar o relevo de verdade em vez de "esticar" por cima."""
    contorno = densificar_contorno(poligono, passo)
    pontos_lista = list(contorno)
    if nos is not None:
        # (usado pelo Zoom 3D) interior = nos da malha renderizada; descarta nos colados no contorno
        import shapely
        dentro = shapely.contains_xy(poligono, nos[:, 0], nos[:, 1])
        cand = nos[dentro]
        if len(cand):
            dist = shapely.distance(poligono.boundary, shapely.points(cand))
            cand = cand[dist > 0.25 * max(passo, 40.0)]
        pontos_lista += [tuple(q) for q in cand]
    elif passo_interior:
        minx, miny, maxx, maxy = poligono.bounds
        mascara_pt = prep(poligono)
        xs_int = np.arange(minx + passo_interior / 2, maxx, passo_interior)
        ys_int = np.arange(miny + passo_interior / 2, maxy, passo_interior)
        for x in xs_int:
            for y in ys_int:
                if mascara_pt.contains(Point(x, y)):
                    pontos_lista.append((x, y))
    pontos = np.array(pontos_lista)
    delaunay = Delaunay(pontos)
    mascara = prep(poligono)
    triangulos = [s for s in delaunay.simplices if mascara.contains(Point(pontos[s].mean(axis=0)))]
    return pontos, np.array(triangulos)


def construir_solido(poligono, elevacao_fn, espessura=None, base_absoluta=None, base_fn=None, espessura_minima=None, nos=None):
    """Extrude um poligono num solido fechado (topo drapeado no relevo real +
    base plana/absoluta/geologica + paredes no perimetro) -- mesma logica de
    ../scripts/06_gerar_solidos_estilizados_cubao.py. Usada tanto pro corpo
    inteiro (extensao ampla, sem recorte) quanto por estado de corte (poligono
    ja recortado pelo plano) -- como o perimetro do poligono recortado inclui
    a nova borda reta do corte, a parede ali vira a face do corte exposta.

    base_fn(x, y) -> Z define uma base GEOLOGICA (ex.: topo da Serra Alta,
    ver elevacao_serra_alta) em vez de espessura fixa/cota absoluta -- usa o
    minimo entre base_fn e (topo - espessura_minima), pra nunca deixar o
    solido mais fino que espessura_minima onde a base geologica fica rasa
    demais (ou ate invertida) perto de onde o corpo aflora."""
    pontos_xy, triangulos_topo = triangular_interior(poligono, PASSO_DENSIFICACAO, None, nos)
    if len(triangulos_topo) == 0:
        vazio = np.zeros((0, 3))
        return vazio, np.zeros((0, 3), dtype=int)
    n = len(pontos_xy)

    z_topo = np.array([elevacao_fn(x, y) for x, y in pontos_xy])
    if base_fn is not None:
        z_geologica = np.array([base_fn(x, y) for x, y in pontos_xy])
        piso_minimo = z_topo - (espessura_minima or 0.0)
        z_base = np.minimum(z_geologica, piso_minimo)
    elif espessura is not None:
        z_base = z_topo - espessura
    else:
        z_base = np.full(n, base_absoluta)

    vertices = np.vstack([np.column_stack([pontos_xy, z_topo]), np.column_stack([pontos_xy, z_base])])
    faces = list(triangulos_topo) + [(f[0] + n, f[2] + n, f[1] + n) for f in triangulos_topo]
    for i in range(n):
        a, b = i, (i + 1) % n
        faces.append((a, b, b + n))
        faces.append((a, b + n, a + n))
    return vertices, np.array(faces)


def construir_corpo_cortado(gdf_corpo, elevacao_fn, eixo, valor_corte, bbox_amplo, invertido=False, **kwargs):
    """Recorta cada poligono do corpo (sill/dique, pode ter varios lobos) pelo
    semiplano do corte (mantem X<=valor ou Y<=valor, ou o lado oposto se
    invertido=True) e extrude cada pedaco resultante -- ao contrario de so
    filtrar triangulos de uma malha fixa, isso gera uma parede de verdade na
    aresta do corte (corpo aparece solido/preenchido no corte, nao vazado)."""
    xmin_a, ymin_a, xmax_a, ymax_a = bbox_amplo
    if eixo == "x":
        caixa = box(valor_corte, ymin_a, xmax_a, ymax_a) if invertido else box(xmin_a, ymin_a, valor_corte, ymax_a)
    else:
        caixa = box(xmin_a, valor_corte, xmax_a, ymax_a) if invertido else box(xmin_a, ymin_a, xmax_a, valor_corte)

    todos_v, todos_f = [], []
    offset = 0
    base_fn_geom = kwargs.pop("base_fn_geom", None)   # soleiras: base por poligono (lamina)
    for geom in gdf_corpo.geometry:
        kw_geom = dict(kwargs)
        if base_fn_geom is not None:
            kw_geom["base_fn"] = base_fn_geom(geom)
        recorte = geom.intersection(caixa)
        if recorte.is_empty:
            continue
        partes = recorte.geoms if hasattr(recorte, "geoms") else [recorte]
        for parte in partes:
            if parte.geom_type != "Polygon" or parte.area < 1.0:
                continue
            v, f = construir_solido(parte, elevacao_fn, **kw_geom)
            if len(v) == 0:
                continue
            todos_v.append(v)
            todos_f.append(f + offset)
            offset += len(v)

    if not todos_v:
        vazio = np.zeros((0, 3))
        return dict(x=vazio[:, 0], y=vazio[:, 1], z=vazio[:, 2], i=[], j=[], k=[])
    vertices = np.vstack(todos_v)
    faces = np.vstack(todos_f)
    return dict(x=vertices[:, 0], y=vertices[:, 1], z=vertices[:, 2], i=faces[:, 0], j=faces[:, 1], k=faces[:, 2])


def construir_decal_plano(poligono, elevacao_fn):
    """So o topo (sem base/paredes) drapeado no relevo real, um pouco acima
    (OFFSET_DECAL_Z) pra nao dar z-fighting com a topografia -- "decalque"
    vetorial do mapa geologico real, nao uma amostragem em grade (ver
    comentario em ORDEM_FORMACOES)."""
    pontos_xy, triangulos = triangular_interior(poligono, PASSO_DENSIFICACAO_DECAL, PASSO_INTERIOR_DECAL)
    if len(triangulos) == 0:
        return np.zeros((0, 3)), np.zeros((0, 3), dtype=int)
    z = np.array([elevacao_fn(x, y) for x, y in pontos_xy]) + OFFSET_DECAL_Z
    return np.column_stack([pontos_xy, z]), triangulos


def construir_decal_cortado(geoms, elevacao_fn, eixo, valor_corte, bbox_amplo, invertido=False):
    """Mesmo recorte por semiplano de construir_corpo_cortado, mas so o topo
    (decalque plano) -- usado pros poligonos do mapa geologico real."""
    xmin_a, ymin_a, xmax_a, ymax_a = bbox_amplo
    if eixo == "x":
        caixa = box(valor_corte, ymin_a, xmax_a, ymax_a) if invertido else box(xmin_a, ymin_a, valor_corte, ymax_a)
    else:
        caixa = box(xmin_a, valor_corte, xmax_a, ymax_a) if invertido else box(xmin_a, ymin_a, xmax_a, valor_corte)

    todos_v, todos_f = [], []
    offset = 0
    for geom in geoms:
        recorte = geom.intersection(caixa)
        if recorte.is_empty:
            continue
        partes = recorte.geoms if hasattr(recorte, "geoms") else [recorte]
        for parte in partes:
            if parte.geom_type != "Polygon" or parte.area < 1.0:
                continue
            v, f = construir_decal_plano(parte, elevacao_fn)
            if len(v) == 0:
                continue
            todos_v.append(v)
            todos_f.append(f + offset)
            offset += len(v)

    if not todos_v:
        vazio = np.zeros((0, 3))
        return dict(x=vazio[:, 0], y=vazio[:, 1], z=vazio[:, 2], i=[], j=[], k=[])
    vertices = np.vstack(todos_v)
    faces = np.vstack(todos_f)
    return dict(x=vertices[:, 0], y=vertices[:, 1], z=vertices[:, 2], i=faces[:, 0], j=faces[:, 1], k=faces[:, 2])


def montar_estado(eixo, j, invertido, grid_x, grid_y, grid_z, grid_contatos, topo_quat, fundo_quat,
                   xs, ys, corpos_gdf, elevacao_fn, bbox_amplo,
                   formacoes_geoms, zmin_hipso, zmax_hipso, idx_satelite):
    """Monta os dados (x,y,z / i,j,k) de todas as traces pra um estado de
    corte -- eixo='x' corta em X, eixo='y' corta em Y; invertido troca qual
    lado fica visivel (mantem X<=valor normal / X>=valor invertido, e o
    equivalente em Y); j = numero de colunas/linhas da grade mantidas."""
    if eixo == "x":
        if invertido:
            cortar = lambda g: g[:, -j:]
            valor_corte = xs[-j]
        else:
            cortar = lambda g: g[:, :j]
            valor_corte = xs[j - 1]
    else:
        if invertido:
            cortar = lambda g: g[-j:, :]
            valor_corte = ys[-j]
        else:
            cortar = lambda g: g[:j, :]
            valor_corte = ys[j - 1]

    gx, gy, gz = cortar(grid_x), cortar(grid_y), cortar(grid_z)
    dados = {
        "topografia": dict(
            x=gx, y=gy, z=gz, surfacecolor=gz,
            colorscale=COLORSCALE_HIPSOMETRICO, cmin=zmin_hipso, cmax=zmax_hipso,
        ),
    }

    for k in range(N_CAMADAS):
        gtopo, gbase = cortar(grid_contatos[k]), cortar(grid_contatos[k + 1])
        px, py, pz, pi, pj, pk = paredes_caixa(gx, gy, gtopo, gbase)
        dados[f"camada_{k}_parede"] = dict(x=px, y=py, z=pz, i=pi, j=pj, k=pk)
        dados[f"camada_{k}_fundo"] = dict(x=gx, y=gy, z=gbase)

    fr = DADOS_MC["par"]["membros_rb"]; fi = DADOS_MC["par"]["membros_ir"]
    c2, c3, c4, c5 = (cortar(grid_contatos[m]) for m in (2, 3, 4, 5))
    membros = dict(membro_rb1=c4 - fr[0][1] * (c4 - c5), membro_rb2=c4 - (fr[0][1] + fr[1][1]) * (c4 - c5), membro_ir=c2 - fi[0][1] * (c2 - c3))
    for chave, gz_m in membros.items():
        # contorno da grade cortada (as 4 bordas): nas bordas expostas e a linha do contato interno na face; um unico traco, com None entre as bordas
        mx, my, mz = [], [], []
        for ix, iy, iz in ((gx[0, :], gy[0, :], gz_m[0, :]), (gx[-1, :], gy[-1, :], gz_m[-1, :]), (gx[:, 0], gy[:, 0], gz_m[:, 0]), (gx[:, -1], gy[:, -1], gz_m[:, -1])):
            mx += list(ix) + [None]; my += list(iy) + [None]; mz += list(iz) + [None]
        dados[chave] = dict(x=mx, y=my, z=mz)

    dados["quaternario_topo"] = dict(x=gx, y=gy, z=cortar(topo_quat))
    dados["quaternario_fundo"] = dict(x=gx, y=gy, z=cortar(fundo_quat))

    for chave, _, _, grupo, _ in itx.CLASSES:   # soleiras e fingers: ate o topo da Serra Alta; diques: corpo vertical
        kw = (dict(base_fn_geom=lambda geom: (lambda hm: (lambda x, y: base_lamina(hm, x, y, elevacao_fn)))(h_minimo_poligono(geom, elevacao_fn)),
                   espessura_minima=ESPESSURA_MINIMA_SILL)
              if grupo == "Soleira" else dict(base_fn=lambda x, y: elevacao_fundo_bloco(x, y, elevacao_fn), espessura_minima=ESPESSURA_MINIMA_SILL))
        dados[chave] = construir_corpo_cortado(corpos_gdf[chave], elevacao_fn, eixo, valor_corte, bbox_amplo, invertido=invertido, **kw)

    for nome in ORDEM_FORMACOES:
        dados[f"geo_{nome}"] = construir_decal_cortado(
            formacoes_geoms.get(nome, []), elevacao_fn, eixo, valor_corte, bbox_amplo, invertido=invertido)

    # sem colorscale/cmin/cmax aqui de proposito -- isso e fixo (definido uma unica vez no
    # fig.add_trace() inicial) e MUITO grande (um stop por vertice da grade, ver main()); repetir
    # em cada frame inflaria o HTML absurdamente pra nada, ja que essas props nao mudam com o corte.
    dados["topografia_satelite"] = dict(x=gx, y=gy, z=gz, surfacecolor=cortar(idx_satelite))
    return dados


def trace_de_tipo(chave, payload):
    if chave.startswith("membro_"):
        return go.Scatter3d(**payload)
    if chave.endswith("_parede") or chave in itx.CHAVES or chave.startswith("geo_"):
        return go.Mesh3d(**payload)
    return go.Surface(**payload)


def main():
    xyz = np.load(TOPO_NPY)
    print(f"Topografia: {xyz.shape[0]} pontos")

    xmin, xmax = xyz[:, 0].min(), xyz[:, 0].max()
    ymin, ymax = xyz[:, 1].min(), xyz[:, 1].max()
    xs = np.linspace(xmin, xmax, RESOLUCAO_GRID_TOPO)
    ys = np.linspace(ymin, ymax, RESOLUCAO_GRID_TOPO)
    grid_x, grid_y = np.meshgrid(xs, ys)
    grid_z = griddata(xyz[:, :2], xyz[:, 2], (grid_x, grid_y), method="linear")
    # preenche buracos (fora do casco convexo dos pontos) com nearest
    grid_z_nearest = griddata(xyz[:, :2], xyz[:, 2], (grid_x, grid_y), method="nearest")
    grid_z = np.where(np.isnan(grid_z), grid_z_nearest, grid_z)

    # contato 0 (topo do pacote) e SEMPRE o proprio relevo real -- nada
    # mapeado por cima da Teresina, entao onde ela existe e sempre ela que
    # aflora. Os contatos de subsuperficie (indice > 0) sao planos
    # inclinados (mergulho regional); o relevo real "erode" o pacote onde
    # o contato calculado fica acima da superficie -- a formacao rasa ali ja
    # foi erodida, expondo a de baixo (por isso outras formacoes tambem
    # afloram em certas areas, nao so a Teresina).
    grid_tilt = Z_REF_TILT + TREND_A * (grid_x - TREND_X0) + TREND_B * (grid_y - TREND_Y0)
    # (agora com espessura variavel + rejeito hipotetico das falhas: modelo_camadas.py; perto da superficie o contato segue o mapa)
    grid_contatos = MC.contatos(grid_x, grid_y, grid_z, grid_tilt, PROFUNDIDADE_CAMADAS, NOMES_CAMADAS, DADOS_MC,
                                rej=REJEITO_3D, faltas=FALTAS_MC)

    # topo do quaternario um pouco ACIMA do decalque geologico (OFFSET_DECAL_Z)
    # -- senao o decalque (desenhado por cima na hipotese antiga) tampava o
    # quaternario quando o modo "Geologia" tava ligado (os dois sao superficies
    # solidas na mesma posicao XY; sem esse desnivel, o Z-buffer decide por
    # cima quem fica em cima e nem sempre e o quaternario).
    OFFSET_QUATERNARIO_Z = OFFSET_DECAL_Z + 2.0
    mascara_quat = grid_z <= QUATERNARIO_LIMIAR_REAL
    topo_quat = np.where(mascara_quat, grid_z + OFFSET_QUATERNARIO_Z, np.nan)
    fundo_quat = np.where(mascara_quat, grid_z - QUATERNARIO_ESPESSURA_REAL, np.nan)

    gdf_lito = gpd.read_file(LITOLOGIA_ATUALIZADA)
    gdf_lito = itx.rotular(gdf_lito)
    corpos_gdf = {chave: gdf_lito[gdf_lito["unidade"] == rotulo] for chave, _, rotulo, _, _ in itx.CLASSES}
    print("intrusivas por classe:", {k: len(g) for k, g in corpos_gdf.items()})
    elevacao_fn = montar_elevador(xyz)
    margem = 0.0   # diques e corpos so ate o limite do bloco
    bbox_amplo = (xmin - margem, ymin - margem, xmax + margem, ymax + margem)

    # inclui sill/dique tambem como decalque plano (alem dos solidos sempre
    # visiveis, dados["sill"]/dados["dique"]) -- senao o modo "Geologia"
    # (mapa em planta flat) ficava com um "buraco" sem cor onde tem
    # intrusiva, ja que so as 6 formacoes sedimentares entravam no decalque.
    # groupby (nao dict comprehension direto) porque cada formacao intrusiva
    # tem VARIOS poligonos (um por lobo/corpo), nao um so como as sedimentares
    # ja dissolvidas -- um dict comprehension simples sobrescreveria e
    # deixaria so o ultimo lobo.
    formacoes_geoms = gdf_lito.groupby("unidade")["geometry"].apply(list).to_dict()
    print(f"Mapa geologico atualizado: {len(gdf_lito)} polígonos ({', '.join(formacoes_geoms)})")
    zmin_hipso, zmax_hipso = float(grid_z.min()), float(grid_z.max())

    # satelite Esri (placeholder ate ter ortomosaico proprio, ver obter_satelite_utm) -- amostrado
    # na mesma grade da topografia. Pra simular textura fotografica numa Surface do Plotly (que so
    # aceita surfacecolor mapeada por colorscale, nao textura de imagem de verdade), cada vertice
    # vira um indice numa colorscale com um "stop" por cor -- MAS o renderizador WebGL (gl-surface3d)
    # tem um limite duro de 256 "shades" na colorscale (testado: uma cor por vertice, 3969 cores
    # numa grade 63x63, deu erro "map requires nshades to be at least size 3969" e a trace nao
    # renderizava nada). Solucao: reduzir a PALETA de cores pra no maximo 256 (quantizacao, estilo
    # GIF/paleta indexada) via Pillow, mantendo a resolucao espacial da grade cheia -- varios
    # vertices proximos passam a compartilhar a cor mais parecida da paleta, mas a malha continua
    # inteira (nao afeta a nitidez espacial, so a variedade de cores).
    from PIL import Image
    raster_satelite = obter_satelite_utm(xmin, ymin, xmax, ymax)
    r_sat, g_sat, b_sat = amostrar_satelite_rgb(raster_satelite, grid_x, grid_y, xmin, ymin, xmax, ymax)
    img_rgb = np.stack([r_sat, g_sat, b_sat], axis=-1).astype(np.uint8)
    img_quant = Image.fromarray(img_rgb, mode="RGB").quantize(colors=256, method=Image.MEDIANCUT)
    paleta = np.array(img_quant.getpalette()[:256 * 3]).reshape(-1, 3)
    n_cores_paleta = len(paleta)
    idx_satelite = np.array(img_quant, dtype=np.float64) / (n_cores_paleta - 1)
    colorscale_satelite = [
        [k / (n_cores_paleta - 1), f"rgb({r},{g},{b})"] for k, (r, g, b) in enumerate(paleta)
    ]

    def montar(eixo, j, invertido=False):
        return montar_estado(eixo, j, invertido, grid_x, grid_y, grid_z, grid_contatos, topo_quat, fundo_quat,
                              xs, ys, corpos_gdf, elevacao_fn, bbox_amplo,
                              formacoes_geoms, zmin_hipso, zmax_hipso, idx_satelite)

    j_vals = np.linspace(J_MIN_CORTE, RESOLUCAO_GRID_TOPO, N_CORTE).astype(int)
    estado_inicial = montar("x", j_vals[-1])  # sem corte (igual a versao original)

    fig = go.Figure()

    OPACIDADE_INICIAL_TOPO = 1.0
    OPACIDADE_MIN_OP = 3  # piso do slider = 0.3 (abaixo disso a superficie "some" contra o fundo escuro)
    fig.add_trace(go.Surface(
        **estado_inicial["topografia"],
        opacity=OPACIDADE_INICIAL_TOPO, showscale=True,
        colorbar=dict(title=dict(text="Elevação (m)", font=dict(color=MARCA_CINZA_CLARO)), x=1.0,
                       tickfont=dict(color=MARCA_CINZA_CLARO)),
        name="Topografia (curvas de nível)",
    ))

    # 5 formacoes drapeadas no relevo -- so paredes (perimetro) + tampa de
    # fundo, tampas de topo foram testadas e descartadas (ver historico:
    # tampa de topo duplicava o terreno, tampa de fundo vazava pela
    # transparencia e lavava a cor).
    for k in range(N_CAMADAS):
        grupo = f"camada_{k}"
        fig.add_trace(go.Mesh3d(
            **estado_inicial[f"camada_{k}_parede"],
            color=CORES_CAMADAS[k], opacity=0.95, name=NOMES_CAMADAS[k],
            flatshading=True, showlegend=True, legendgroup=grupo, legendrank=4 + k,
        ))
        fig.add_trace(go.Surface(
            **estado_inicial[f"camada_{k}_fundo"],
            colorscale=[[0, CORES_CAMADAS[k]], [1, CORES_CAMADAS[k]]], showscale=False,
            opacity=0.95, name=f"{NOMES_CAMADAS[k]} (fundo)", showlegend=False, legendgroup=grupo,
        ))

    # deposito quaternario: veneer fino, so onde o relevo real fica abaixo do
    # limiar (fundo de vale). NaN nas celulas fora da mascara -- o Plotly
    # simplesmente deixa essas celulas sem desenhar (vira um "buraco" na
    # superficie, exatamente o efeito de mascara que queremos).
    colorscale_quat = [[0, COR_QUATERNARIO], [1, COR_QUATERNARIO]]
    fig.add_trace(go.Surface(
        **estado_inicial["quaternario_topo"], colorscale=colorscale_quat, showscale=False,
        opacity=1.0, name="Depósito quaternário", showlegend=True, legendgroup="quaternario", legendrank=1,
    ))
    fig.add_trace(go.Surface(
        **estado_inicial["quaternario_fundo"], colorscale=colorscale_quat, showscale=False,
        legendgroup="quaternario",
        opacity=1.0, name="Depósito quaternário (fundo)", showlegend=False,
    ))

    for i, (chave, _, nome, _, cor) in enumerate(itx.CLASSES):
        fig.add_trace(go.Mesh3d(
            **estado_inicial[chave],
            color=cor, opacity=1.0, name=nome, showlegend=len(corpos_gdf[chave]) > 0, legendrank=2 + i / 10,
            flatshading=True,
            lighting=dict(ambient=0.5, diffuse=0.8, specular=0.2),
        ))

    # decalques do mapa geologico real -- comecam invisiveis (modo padrao =
    # hipsometria), o botao "Cor: Geologia" so troca visible=True/False
    # (sem precisar de restyle de colorscale/frame hack: sao traces
    # separadas da topografia, nao um surfacecolor nela).
    for nome in ORDEM_FORMACOES:
        fig.add_trace(go.Mesh3d(
            **estado_inicial[f"geo_{nome}"],
            color=CORES_FORMACOES_MAPA[nome], opacity=1.0, name=nome, showlegend=False,
            visible=False, flatshading=False,
            lighting=dict(ambient=0.9, diffuse=0.3, specular=0.0),
        ))

    # satelite Esri -- colorscale/cmin/cmax fixos aqui (unica vez, NAO repetidos por frame, ver
    # nota em montar_estado). Comeca invisivel, terceiro modo do botao Hipsometria/Geologia/Satelite.
    fig.add_trace(go.Surface(
        **estado_inicial["topografia_satelite"],
        colorscale=colorscale_satelite, cmin=0, cmax=1, showscale=False,
        opacity=1.0, name="Satélite (Esri, provisório)", showlegend=False, visible=False,
    ))

    # membros (hipotese): linhas pontilhadas dos contatos internos do Rio Bonito (Sideropolis/Paraguacu/Triunfo) e do Irati
    # (Assistencia/Taquaral); proporcoes do relatorio Criciuma (CPRM) e de Costa (2015). Nao mudam a cor das unidades.
    for i, chave in enumerate(("membro_rb1", "membro_rb2", "membro_ir")):
        fig.add_trace(go.Scatter3d(
            **estado_inicial[chave], mode="lines", line=dict(color="rgba(255,255,255,0.85)", width=3, dash="dot"),
            name="Membros (hipótese)", legendgroup="membros", showlegend=(i == 0), hoverinfo="skip", legendrank=3.5,
        ))

    # seta do norte -- trace 3D fixa (nao entra na lista de indices dos frames
    # de corte, entao nao muda com a posicao/direcao do corte). Aponta +Y
    # (norte real em UTM), gira junto com a camera ao orbitar a cena (ao
    # contrario de um overlay 2D fixo na tela, que nao indicaria norte de
    # verdade numa cena 3D que o usuario pode rotacionar livremente).
    # Fica FORA da extensao real do modelo nos 3 eixos (X, Y E Z ganham
    # margem extra so pra caber ela) -- ha um lobo do sill bem no canto
    # nordeste real dos dados, entao so afastar em X (ou so elevar em Z) nao
    # bastava, ainda ficava "colada" nele em varios angulos de camera. Afasta
    # em X, afasta em Y (passa do proprio ymax, nao só encosta nele) E eleva
    # em Z ao mesmo tempo.
    comprimento_seta = (ymax - ymin) * 0.07
    margem_seta_x = (xmax - xmin) * 0.18
    seta_x = xmax + margem_seta_x * 0.75
    margem_seta_y = (ymax - ymin) * 0.05
    seta_y1 = ymax + margem_seta_y * 0.6
    seta_y0 = seta_y1 - comprimento_seta
    margem_seta_z = (grid_z.max() - grid_z.min()) * 0.25
    seta_z = grid_z.max() + margem_seta_z
    fig.add_trace(go.Scatter3d(
        x=[seta_x, seta_x], y=[seta_y0, seta_y1], z=[seta_z, seta_z],
        mode="lines", line=dict(color=MARCA_ROXO, width=7),
        showlegend=False, hoverinfo="skip",
    ))
    fig.add_trace(go.Cone(
        x=[seta_x], y=[seta_y1], z=[seta_z], u=[0], v=[comprimento_seta * 0.5], w=[0],
        anchor="tip", sizemode="absolute", sizeref=comprimento_seta * 0.4,
        colorscale=[[0, MARCA_ROXO], [1, MARCA_ROXO]], showscale=False, hoverinfo="skip",
    ))
    fig.add_trace(go.Scatter3d(
        x=[seta_x], y=[seta_y1 + comprimento_seta * 0.2], z=[seta_z],
        mode="text", text=["N"], textfont=dict(size=18, color=MARCA_ROXO, family=MARCA_FONTE),
        showlegend=False, hoverinfo="skip",
    ))

    # pontos de campo (catalogo unificado, 308 pontos reais medidos em campo) --
    # trace 3D fixa (nao clipada pela ferramenta de corte, igual seta/satelite),
    # colorida por litologia_padronizada, popup no hover com dados da tabela de
    # atributos. Comeca invisivel, toggle proprio.
    idx_pontos_campo = len(fig.data)
    if PONTOS_CAMPO_GPKG.exists():
        gdf_campo = gpd.read_file(PONTOS_CAMPO_GPKG)
        cores_campo = [CORES_LITOLOGIA_CAMPO.get(lit, COR_LITOLOGIA_PADRAO) for lit in gdf_campo["litologia_padronizada"]]
        hover_campo = [
            f"<b>{row.nome_itc}</b> ({row.ponto_id})<br>"
            f"Litologia: {row.litologia_padronizada}<br>"
            f"Tipo: {row.tipo_ponto}<br>"
            f"Qualidade: {row.qualidade_dado}<br>"
            f"Z: {row.Z_m:.0f} m<br>"
            f"{(row.descricao_campo or '')[:120]}"
            for row in gdf_campo.itertuples()
        ]
        fig.add_trace(go.Scatter3d(
            x=gdf_campo.geometry.x, y=gdf_campo.geometry.y, z=gdf_campo["Z_m"],
            mode="markers", marker=dict(size=4, color=cores_campo, line=dict(color=MARCA_CINZA_CLARO, width=0.5)),
            text=hover_campo, hoverinfo="text",
            name="Pontos de Campo", showlegend=False, visible=False,
        ))

    # geoquimica bruta real (QMC_TAIO_TODOS, 41 amostras), coloridas por
    # classificacao Alto/Baixo-Ti -- trace 3D fixa, mesmo padrao dos Pontos
    # de Campo (nao clipada pelo corte, toggle proprio). 3 amostras de
    # referencia (sem ponto/corpo associado) ficam de fora por nao terem
    # coordenada real; as demais com ponto_id mas sem utm_e/utm_n na planilha
    # (ex.: ITC-44B) usam a coordenada do ponto de campo correspondente.
    idx_geoq = len(fig.data)
    if GEOQUIMICA_CSV.exists():
        df_geoq = pd.read_csv(GEOQUIMICA_CSV)
        if PONTOS_CAMPO_GPKG.exists():
            coord_campo = {row.ponto_id: (row.geometry.x, row.geometry.y) for row in gdf_campo.itertuples()}
            for i, row in df_geoq.iterrows():
                if pd.isna(row["utm_e"]) and pd.notna(row["ponto_id"]):
                    xy = coord_campo.get(row["ponto_id"])
                    if xy:
                        df_geoq.loc[i, "utm_e"], df_geoq.loc[i, "utm_n"] = xy
        df_geoq_coord = df_geoq.dropna(subset=["utm_e", "utm_n"])
        z_geoq = [elevacao_fn(x, y) for x, y in zip(df_geoq_coord["utm_e"], df_geoq_coord["utm_n"])]
        cores_geoq = [COR_TI_ALTO if t == "Alto-Ti" else COR_TI_BAIXO for t in df_geoq_coord["classificacao_ti"]]
        hover_geoq = [
            f"<b>{row.amostra}</b> ({row.classificacao_ti})<br>{row.origem}<br>"
            f"TiO₂ {row.TiO2:.2f}% · SiO₂ {row.SiO2:.1f}%"
            for row in df_geoq_coord.itertuples()
        ]
        fig.add_trace(go.Scatter3d(
            x=df_geoq_coord["utm_e"], y=df_geoq_coord["utm_n"], z=z_geoq,
            mode="markers",
            marker=dict(size=5, symbol="diamond", color=cores_geoq, line=dict(color=MARCA_CINZA_CLARO, width=0.5)),
            text=hover_geoq, hoverinfo="text",
            name="Geoquímica (Alto/Baixo-Ti)", showlegend=False, visible=False,
        ))

    # falhas e fraturas: CPRM (SIG SC 1:500.000) em linhas drapeadas (falha azul, fratura rosa) + falhas de campo
    # (pontos estruturais classificados como falha/fratura, pretos) -- traces fixas, toggle "Estruturas"
    idx_estr = []
    gpkg_regional = PONTOS_CAMPO_GPKG.parent.parent.parent / "dados_base" / "geologia_regional_sc.gpkg"
    if gpkg_regional.exists():
        est_cprm = gpd.read_file(gpkg_regional, layer="estrutura")
        janela_est = box(xmin, ymin, xmax, ymax)
        for categoria, cor, larg in (("Falha", "#2563EB", 6), ("Fratura", "#D81B73", 4)):
            ex, ey, ez = [], [], []
            for g in est_cprm.loc[est_cprm["categoria"] == categoria, "geometry"]:
                inter = g.intersection(janela_est)
                for seg in ([inter] if inter.geom_type == "LineString" else list(getattr(inter, "geoms", []))):
                    if seg.geom_type != "LineString" or seg.length < 30:
                        continue
                    n_seg = max(int(seg.length // 120), 2)
                    for d_seg in np.linspace(0, seg.length, n_seg):
                        q = seg.interpolate(d_seg)
                        ex.append(q.x); ey.append(q.y); ez.append(elevacao_fn(q.x, q.y) + 12)
                    ex.append(None); ey.append(None); ez.append(None)
            if ex:
                idx_estr.append(len(fig.data))
                fig.add_trace(go.Scatter3d(
                    x=ex, y=ey, z=ez, mode="lines", line=dict(color=cor, width=larg),
                    name=f"{categoria} (CPRM)", showlegend=False, visible=False, hoverinfo="name",
                ))
    pts_estr = PONTOS_CAMPO_GPKG.parent / "nuvem_pontos_direcoes.gpkg"
    if pts_estr.exists():
        gdf_estr = gpd.read_file(pts_estr)
        gdf_estr = gdf_estr[gdf_estr["classificacao"].isin(["falha_ou_dique_ambiguo_relevo_negativo", "fratura_falha"])]
    # linha de superficie (rumo) de cada falha de campo: segmento de 500 m ao longo do azimute/strike, drapeado
    if pts_estr.exists() and len(gdf_estr):
        lx, ly, lz, lt = [], [], [], []
        for r in gdf_estr.itertuples():
            if r.azimute_ou_strike_deg != r.azimute_ou_strike_deg:
                continue
            ux, uy = np.sin(np.radians(r.azimute_ou_strike_deg)), np.cos(np.radians(r.azimute_ou_strike_deg))
            for f in np.linspace(-250, 250, 6):
                px, py = r.geometry.x + f * ux, r.geometry.y + f * uy
                lx.append(px); ly.append(py); lz.append(elevacao_fn(px, py) + 12)
                lt.append(f"<b>{r.ponto_id}</b><br>{r.classificacao}<br>Azimute: {r.azimute_ou_strike_deg:.0f}°")
            lx.append(None); ly.append(None); lz.append(None); lt.append(None)
        idx_estr.append(len(fig.data))
        fig.add_trace(go.Scatter3d(x=lx, y=ly, z=lz, mode="lines", line=dict(color="#000000", width=5),
                                   text=lt, name="Falha de campo", showlegend=False, visible=False, hoverinfo="text"))
    print(f"estruturas 3D: {len(idx_estr)} traces")

    # lineamentos de superficie (satelite): positivo (verde) e negativo (laranja), mesmo padrao da secao/webmap
    idx_lin = []
    lin_gpkg = PONTOS_CAMPO_GPKG.parent.parent / "lineamentos_direcoes.gpkg"
    if lin_gpkg.exists():
        lin = gpd.read_file(lin_gpkg).to_crs(31982)
        janela_lin = box(xmin, ymin, xmax, ymax)
        for tipo, cor in (("Positivo", "#2E7D5B"), ("Negativo", "#E8A33D")):
            ex, ey, ez = [], [], []
            for g in lin.loc[lin["tipo"] == tipo, "geometry"]:
                inter = g.intersection(janela_lin)
                for seg in ([inter] if inter.geom_type == "LineString" else list(getattr(inter, "geoms", []))):
                    if seg.geom_type != "LineString" or seg.length < 30:
                        continue
                    for d_seg in np.linspace(0, seg.length, max(int(seg.length // 120), 2)):
                        q = seg.interpolate(d_seg)
                        ex.append(q.x); ey.append(q.y); ez.append(elevacao_fn(q.x, q.y) + 10)
                    ex.append(None); ey.append(None); ez.append(None)
            if ex:
                idx_lin.append(len(fig.data))
                fig.add_trace(go.Scatter3d(x=ex, y=ey, z=ez, mode="lines", line=dict(color=cor, width=5),
                                           name=f"Lineamento {tipo.lower()}", showlegend=False, visible=False, hoverinfo="name"))

    idx_geo_inicio = 1 + ORDEM_TRACES_RESTO.index(CHAVES_GEO[0])  # indice da 1a trace de decalque
    idx_satelite_trace = 1 + ORDEM_TRACES_RESTO.index("topografia_satelite")

    # 4 modos de corte: eixo x/y, cada um normal (mantem lado "menor") ou
    # invertido (mantem lado "maior") -- deixa escolher de qual lado o corte
    # "entra" (Leste-Oeste/Oeste-Leste, Norte-Sul/Sul-Norte).
    MODOS_CORTE = [("x", False, "x"), ("x", True, "xinv"), ("y", False, "y"), ("y", True, "yinv")]
    print(f"Pre-calculando ferramenta de corte: {len(MODOS_CORTE)} modos x {N_CORTE} posicoes...")
    n_traces_total = 1 + len(ORDEM_TRACES_RESTO)
    frames = []
    for eixo, invertido, modo in MODOS_CORTE:
        for p, j in enumerate(j_vals):
            estado = montar(eixo, j, invertido)
            dados_frame = [go.Surface(**estado["topografia"])] + [
                trace_de_tipo(chave, estado[chave]) for chave in ORDEM_TRACES_RESTO
            ]
            frames.append(go.Frame(data=dados_frame, name=f"{modo}_{p}", traces=list(range(n_traces_total))))
    # os quadros so precisam levar o que muda com o corte: x/y das superficies sao a mesma grade da figura inicial em todos os
    # quadros (so o z muda). So saem do quadro se forem IGUAIS aos da figura (conferido aqui); o Plotly completa o resto.
    import numpy as _np
    def _igual(u, v):
        try:
            return u is not None and v is not None and _np.array_equal(_np.asarray(u, dtype=float), _np.asarray(v, dtype=float), equal_nan=True)
        except Exception:
            return False
    n_xy_fora = n_xy_mantido = 0
    for fr_ in frames:
        for pos_, tr_ in zip(fr_.traces, fr_.data):
            base_ = fig.data[pos_]
            if tr_.type == "surface" and base_.type == "surface":
                if _igual(tr_.x, base_.x) and _igual(tr_.y, base_.y):
                    tr_.x = None; tr_.y = None; n_xy_fora += 1
                else:
                    n_xy_mantido += 1
    print(f"Quadros do corte: x/y de {n_xy_fora} superficies fora dos quadros (iguais a figura inicial); {n_xy_mantido} mantidos (diferentes)")
    # coordenadas em float32 (metade do tamanho do arquivo): em UTM o erro maximo e ~0,25 m (medido), muito abaixo da precisao dos dados
    def _a32(tr_):
        for atr_ in ("x", "y", "z"):
            v_ = getattr(tr_, atr_, None)
            if isinstance(v_, _np.ndarray) and v_.dtype == _np.float64:
                setattr(tr_, atr_, v_.astype(_np.float32))
    for tr_ in fig.data:
        _a32(tr_)
    for fr_ in frames:
        for tr_ in fr_.data:
            _a32(tr_)
    fig.frames = frames

    # zaxis com folga extra no topo (margem_seta_z) so pra caber a seta do norte, elevada
    # acima do relevo de proposito (ver comentario acima).
    zmin, zmax = grid_z.min() - max(PROFUNDIDADE_CAMADAS), grid_z.max() + margem_seta_z
    eixo_3d = dict(
        gridcolor="#3D3560", zerolinecolor="#3D3560", showbackground=True,
        backgroundcolor=MARCA_NAVY, color=MARCA_CINZA_CLARO,
    )
    fig.update_layout(
        paper_bgcolor=MARCA_NAVY,
        font=dict(family=MARCA_FONTE, color=MARCA_CINZA_CLARO),
        scene=dict(
            # xaxis/yaxis com folga extra a nordeste (margem_seta_x/y) so pra caber a seta
            # do norte, que fica fora da extensao real do modelo de proposito (ver comentario acima).
            xaxis=dict(title="X (UTM)", range=[xmin, xmax + margem_seta_x], **eixo_3d),
            yaxis=dict(title="Y (UTM)", range=[ymin, ymax + margem_seta_y], **eixo_3d),
            zaxis=dict(title="Z (m)", range=[zmin, zmax], **eixo_3d),
            aspectmode="manual",
            aspectratio=dict(
                x=1,
                y=(ymax - ymin) / (xmax - xmin),
                z=EXAGERO_Z * (grid_z.max() - grid_z.min()) / (xmax - xmin),
            ),
        ),
        legend=dict(x=0.02, y=0.98, bgcolor="rgba(45,10,74,0.75)", bordercolor=MARCA_ROXO, borderwidth=1,
                    font=dict(color=MARCA_CINZA_CLARO)),
        margin=dict(l=0, r=0, t=10, b=116),
        updatemenus=[
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.98, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[dict(label="Sólido: OFF", method="skip")],
            ),
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.88, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[dict(label="Leste-Oeste", method="skip"), dict(label="Oeste-Leste", method="skip")],
            ),
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.78, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[dict(label="Norte-Sul", method="skip"), dict(label="Sul-Norte", method="skip")],
            ),
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.68, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[
                    dict(label="Hipsometria", method="restyle",
                         args=[{"visible": [True] + [False] * len(CHAVES_GEO) + [False]},
                               [0] + list(range(idx_geo_inicio, idx_geo_inicio + len(CHAVES_GEO))) + [idx_satelite_trace]]),
                    dict(label="Geologia", method="restyle",
                         args=[{"visible": [False] + [True] * len(CHAVES_GEO) + [False]},
                               [0] + list(range(idx_geo_inicio, idx_geo_inicio + len(CHAVES_GEO))) + [idx_satelite_trace]]),
                    dict(label="Satélite", method="restyle",
                         args=[{"visible": [False] + [False] * len(CHAVES_GEO) + [True]},
                               [0] + list(range(idx_geo_inicio, idx_geo_inicio + len(CHAVES_GEO))) + [idx_satelite_trace]]),
                ],
            ),
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.58, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[dict(label="Tema: Escuro", method="skip"), dict(label="Tema: Claro", method="skip")],
            ),
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.48, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[dict(label="Topografia: ON", method="skip")],
            ),
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.38, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[dict(label="Pontos de Campo: OFF", method="skip")],
            ),
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.28, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[
                    dict(label="Corte: ON", method="skip"),
                    dict(label="Girar: ON", method="skip"),
                ],
            ),
            dict(
                type="buttons", direction="left", showactive=False,
                x=0.98, y=0.18, xanchor="right", yanchor="top",
                bgcolor=MARCA_ROXO_ESCURO, bordercolor=MARCA_ROXO, borderwidth=1.5,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                buttons=[dict(label="Geoquímica: OFF", method="skip")],
            ),
        ],
        sliders=[
            dict(
                active=round(OPACIDADE_INICIAL_TOPO * 10) - OPACIDADE_MIN_OP,
                currentvalue=dict(prefix="Opacidade: ", xanchor="left", font=dict(color=MARCA_CINZA_CLARO)),
                pad=dict(t=12, b=10),
                x=0.02, y=0.0, len=0.4, xanchor="left",
                bgcolor=MARCA_ROXO_ESCURO, activebgcolor=MARCA_ROXO, bordercolor=MARCA_ROXO,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                steps=[
                    # opacidade aplica na topografia (trace 0) E nos decalques de
                    # geologia juntos -- so o que estiver visivel (hipsometria OU
                    # geologia) responde de verdade, mas assim funciona nos dois
                    # modos sem precisar rastrear qual ta ativo. Piso em
                    # OPACIDADE_MIN_OP (nao 0.1) -- superficie 3D translucida contra
                    # o fundo escuro "some" visualmente em opacidades muito baixas
                    # (blend quase invisivel), entao o slider nunca deixa passar
                    # disso.
                    dict(
                        method="restyle",
                        args=[{"opacity": op / 10},
                              [0] + list(range(idx_geo_inicio, idx_geo_inicio + len(CHAVES_GEO))) + [idx_satelite_trace]],
                        label=f"{op / 10:.1f}",
                    )
                    for op in range(OPACIDADE_MIN_OP, 11)
                ],
            ),
            dict(
                active=N_CORTE - 1,
                currentvalue=dict(prefix="Corte (Leste-Oeste) em X: ", xanchor="left", font=dict(color=MARCA_CINZA_CLARO)),
                pad=dict(t=12, b=10),
                x=0.55, y=0.0, len=0.4, xanchor="left",
                bgcolor=MARCA_ROXO_ESCURO, activebgcolor=MARCA_ROXO, bordercolor=MARCA_ROXO,
                font=dict(color=MARCA_CINZA_CLARO, family=MARCA_FONTE),
                steps=[
                    dict(
                        method="animate",
                        args=[[f"x_{p}"], dict(mode="immediate", frame=dict(duration=0, redraw=True), transition=dict(duration=0))],
                        label=f"{xs[j - 1]:.0f}",
                    )
                    for p, j in enumerate(j_vals)
                ],
            ),
        ],
    )

    for _m in fig.layout.updatemenus:
        _m.visible = False

    eixos_js = ",\n        ".join(
        "{nome:'%s', prefixo:'%s', valores:[%s]}" % (
            modo, prefixo,
            ",".join(f"{v:.1f}" for v in valores),
        )
        for modo, prefixo, valores in [
            ("x", "Corte (Leste-Oeste) em X: ", [xs[j - 1] for j in j_vals]),
            ("xinv", "Corte (Oeste-Leste) em X: ", [xs[-j] for j in j_vals]),
            ("y", "Corte (Norte-Sul) em Y: ", [ys[j - 1] for j in j_vals]),
            ("yinv", "Corte (Sul-Norte) em Y: ", [ys[-j] for j in j_vals]),
        ]
    )
    indices_solido = [0] + list(range(1, 1 + 2 * N_CAMADAS))  # topografia + paredes/fundos das camadas
    logo_b64 = logo_base64()
    marca_html = f"""
    (function() {{
        var style = document.createElement('style');
        style.textContent = 'body {{ background: {MARCA_NAVY}; margin: 0; }}';
        document.head.appendChild(style);
        var logo = document.createElement('img');
        logo.src = 'data:image/png;base64,{logo_b64}';
        logo.style.cssText = 'position:fixed; top:8px; right:12px; width:46px; height:46px; ' +
            'border-radius:50%; border:2px solid {MARCA_ROXO}; box-shadow:0 0 10px rgba(19,187,230,0.6); z-index:1000;';
        document.body.appendChild(logo);
        var atribuicao = document.createElement('div');
        atribuicao.textContent = 'Criado por Afonso Henrique de Jesus';
        atribuicao.style.cssText = 'position:fixed; bottom:6px; left:14px; color:{MARCA_CINZA_CLARO}; ' +
            'opacity:0.55; font-family:{MARCA_FONTE}; font-size:11px; z-index:1000;';
        document.body.appendChild(atribuicao);
    }})();
    """ if logo_b64 else ""

    ux_js = (Path(__file__).parent / "ux_logica.js").read_text(encoding="utf-8")
    ux_js += "\n" + (Path(__file__).parent / "ux_legenda.js").read_text(encoding="utf-8")
    ux_cores = (Path(__file__).parent / "ux_cores.css").read_text(encoding="utf-8")
    ux_cores = ux_cores.replace(".grupo[class", "#barra-ferramentas .grupo[class").replace(".grupo.c-link", "#barra-ferramentas .grupo.c-link")
    UX_CORES_JS = json.dumps(ux_cores)
    post_script = f"""
    {marca_html}
    {ux_js}
    (function() {{
        var N_CORTE = {N_CORTE};
        var INDICE_PONTOS_CAMPO = {idx_pontos_campo};
        var INDICE_GEOQUIMICA = {idx_geoq};
        var INDICES_ESTRUTURAS = {idx_estr};
        var INDICES_LINEAMENTOS = {idx_lin};
        var EIXOS = [
        {eixos_js}
        ];
        var INDICES_SOLIDO = {indices_solido};
        var eixoAtual = 0;
        var invCorte = false;  // 'Inverter lado': usa o eixo espelhado (xinv/yinv)
        var gd = document.getElementsByClassName('plotly-graph-div')[0];

        function stepsParaEixo(e) {{
            var info = EIXOS[e];
            var steps = [];
            for (var p = 0; p < N_CORTE; p++) {{
                steps.push({{
                    method: 'animate',
                    args: [[info.nome + '_' + p], {{mode: 'immediate', frame: {{duration: 0, redraw: true}}, transition: {{duration: 0}}}}],
                    label: info.valores[p].toFixed(0),
                }});
            }}
            return steps;
        }}

        // UX: Plotly.animate com mode 'immediate' rejeita a promessa quando outro quadro a interrompe (normal aqui:
        // o corte anima de passo em passo); sem o catch isso aparecia como "Uncaught (in promise)" no console.
        function animarPara(quadro) {{
            var p = Plotly.animate(gd, [quadro], {{mode: 'immediate', frame: {{duration: 0, redraw: true}}, transition: {{duration: 0}}}});
            if (p && p.catch) p.catch(function() {{}});
            return p;
        }}

        function irParaEixo(e, pos) {{
            eixoAtual = e;
            invCorte = (e % 2 === 1);
            var p = (pos === undefined) ? N_CORTE - 1 : pos;  // sem pos: sem corte
            Plotly.relayout(gd, {{
                'sliders[1].steps': stepsParaEixo(e),
                'sliders[1].active': p,
                'sliders[1].currentvalue.prefix': EIXOS[e].prefixo,
            }});
            animarPara(EIXOS[e].nome + '_' + p);
        }}
        function corteLigado() {{ return gd.layout.sliders[1].active !== N_CORTE - 1; }}

        // "Solido": forca opacidade 1.0 na topografia + camadas (que normalmente
        // ficam <1 pra dar transparencia) -- ajuda a ver o contato entre
        // unidades no corte sem a transparencia atrapalhando. OFF restaura a
        // opacidade da topografia pro valor do slider de opacidade atual.
        function irParaSolido(ativado) {{
            var l = UX.novoLote();
            if (ativado) {{
                l.restyle({{opacity: 1.0}}, INDICES_SOLIDO);
            }} else {{
                var step = gd.layout.sliders[0].steps[gd.layout.sliders[0].active];
                l.restyle({{opacity: step.args[0].opacity}}, [0]);
                l.restyle({{opacity: 0.95}}, INDICES_SOLIDO.slice(1));
            }}
            UX.aplicarLote(Plotly, gd, l);   // um unico redesenho
        }}

        // UX (Tesler): o que o usuario escondeu pela legenda continua escondido quando um controle liga a camada de novo.
        var ocultasLeg = [];
        function visibilidadePara(indices, permitido) {{
            var atual = gd.data.map(function(t) {{ return t.visible; }});
            var perm = atual.map(function(v) {{ return v !== false; }});
            indices.forEach(function(i) {{ perm[i] = permitido; }});
            var r = UX.visibilidadeFinal({{atual: atual, permitido: perm, ocultas: ocultasLeg}});
            ocultasLeg = r.ocultas;
            return indices.map(function(i) {{ return r.visible[i]; }});
        }}
        function ligarCurvas(indices, ligado) {{
            if (!indices.length) return Promise.resolve();
            var l = UX.novoLote();
            l.restyle({{visible: visibilidadePara(indices, ligado)}}, indices);
            return UX.aplicarLote(Plotly, gd, l);
        }}

        // botoes de liga/desliga (Solido, Topografia, Pontos de Campo) viram
        // um clique so (alterna estado) em vez de par ON/OFF -- so os
        // seletores tematicos (direcao do corte, cor, tema) continuam com
        // varios botoes, ja que sao uma ESCOLHA entre opcoes, nao um
        // liga/desliga de verdade. indiceMenu = posicao em updatemenus,
        // usado pra atualizar o texto do proprio botao depois do clique.
        // UX (Doherty): os menus do Plotly estao escondidos (visible=false); o texto deles nao aparece em lugar nenhum,
        // entao atualiza-lo era so uma 2a chamada ao Plotly em cada clique. A barra HTML mostra o estado.
        function atualizarLabelBotao(indiceMenu, texto, indiceBotao) {{}}

        var solidoAtivo = false;
        function alternarSolido() {{
            solidoAtivo = !solidoAtivo;
            irParaSolido(solidoAtivo);
            atualizarLabelBotao(0, solidoAtivo ? 'Sólido: ON' : 'Sólido: OFF');
        }}

        var topografiaAtiva = true;
        function alternarTopografia() {{
            topografiaAtiva = !topografiaAtiva;
            ligarCurvas([0], topografiaAtiva);
            atualizarLabelBotao(5, topografiaAtiva ? 'Topografia: ON' : 'Topografia: OFF');
        }}

        var pontosCampoAtivos = false;
        function alternarPontosCampo() {{
            pontosCampoAtivos = !pontosCampoAtivos;
            ligarCurvas([INDICE_PONTOS_CAMPO], pontosCampoAtivos);
            atualizarLabelBotao(6, pontosCampoAtivos ? 'Pontos de Campo: ON' : 'Pontos de Campo: OFF');
        }}

        var lineamentosAtivos = false;
        function alternarLineamentos() {{
            lineamentosAtivos = !lineamentosAtivos;
            ligarCurvas(INDICES_LINEAMENTOS, lineamentosAtivos);
        }}

        var estruturasAtivas = false;
        function alternarEstruturas() {{
            estruturasAtivas = !estruturasAtivas;
            ligarCurvas(INDICES_ESTRUTURAS, estruturasAtivas);
        }}

        var geoquimicaAtiva = false;
        function alternarGeoquimica() {{
            geoquimicaAtiva = !geoquimicaAtiva;
            ligarCurvas([INDICE_GEOQUIMICA], geoquimicaAtiva);
            atualizarLabelBotao(8, geoquimicaAtiva ? 'Geoquímica: ON' : 'Geoquímica: OFF');
        }}

        // tema claro/escuro -- cores dos corpos/camadas/decalques sao
        // proprias (nao mudam), so a "moldura" (fundo, eixos 3d, legenda,
        // botoes, slider, colorbar) muda.
        var TEMA = {{
            escuro: {{
                paper: '{MARCA_NAVY}', sceneBg: '{MARCA_NAVY}', texto: '{MARCA_CINZA_CLARO}',
                grid: '#3D3560', legendBg: 'rgba(45,10,74,0.75)', botaoBg: '{MARCA_ROXO_ESCURO}',
            }},
            claro: {{
                paper: '{MARCA_CINZA_CLARO}', sceneBg: '#FFFFFF', texto: '{MARCA_NAVY}',
                grid: '#D0D0D8', legendBg: 'rgba(255,255,255,0.85)', botaoBg: '#EDE3FF',
            }},
        }};

        function aplicarTema(nome) {{
            var t = TEMA[nome];
            var patch = {{
                paper_bgcolor: t.paper,
                'font.color': t.texto,
                'title.font.color': t.texto,
                'legend.bgcolor': t.legendBg, 'legend.font.color': t.texto,
            }};
            ['xaxis', 'yaxis', 'zaxis'].forEach(function(eixo) {{
                patch['scene.' + eixo + '.backgroundcolor'] = t.sceneBg;
                patch['scene.' + eixo + '.gridcolor'] = t.grid;
                patch['scene.' + eixo + '.zerolinecolor'] = t.grid;
                patch['scene.' + eixo + '.color'] = t.texto;
            }});
            for (var m = 0; m < 9; m++) {{
                patch['updatemenus[' + m + '].bgcolor'] = t.botaoBg;
                patch['updatemenus[' + m + '].font.color'] = t.texto;
            }}
            for (var s = 0; s < 2; s++) {{
                patch['sliders[' + s + '].bgcolor'] = t.botaoBg;
                patch['sliders[' + s + '].font.color'] = t.texto;
                patch['sliders[' + s + '].currentvalue.font.color'] = t.texto;
            }}
            var lote = UX.novoLote();
            lote.relayout(patch);
            lote.restyle({{'colorbar.tickfont.color': t.texto, 'colorbar.title.font.color': t.texto}}, [0]);
            UX.aplicarLote(Plotly, gd, lote);   // um unico redesenho (antes: relayout + restyle)
            document.body.style.background = t.paper;
            var raiz = document.documentElement.style, claro = nome === 'claro';
            raiz.setProperty('--barra-bg', claro ? '#FFFFFF' : '{MARCA_ROXO_ESCURO}');
            raiz.setProperty('--barra-txt', claro ? '{MARCA_NAVY}' : '{MARCA_CINZA_CLARO}');
            raiz.setProperty('--barra-btn', claro ? '#EDE3FF' : '{MARCA_NAVY}');
        }}

        // animacao inicial de corte: varre o corte atual (eixo Leste-Oeste,
        // que ja comeca ativo) de "tudo cortado" (posicao 0) ate "sem corte"
        // (ultima posicao) e volta, em loop continuo (vaivem/bounce) enquanto
        // ligada -- comeca sozinha ao carregar a pagina (efeito de
        // apresentacao). Botao "Animação: ON/OFF" liga/desliga (OFF
        // interrompe o loop e pula direto pro estado sem corte; ON toca de
        // novo a qualquer momento).
        var animandoCorte = false;
        var timerAnimacaoCorte = null;
        var DURACAO_PASSO_ANIMACAO = 220;  // ms entre posicoes do corte

        function pararAnimacaoCorte() {{
            if (timerAnimacaoCorte) {{ clearTimeout(timerAnimacaoCorte); timerAnimacaoCorte = null; }}
            animandoCorte = false;
            var posFinal = N_CORTE - 1;
            Plotly.relayout(gd, {{'sliders[1].active': posFinal}});
            animarPara(EIXOS[eixoAtual].nome + '_' + posFinal);
        }}

        function tocarAnimacaoCorte() {{
            animandoCorte = true;
            var p = 0;
            var direcao = 1;
            function passo() {{
                if (!animandoCorte) return;
                Plotly.relayout(gd, {{'sliders[1].active': p}});
                animarPara(EIXOS[eixoAtual].nome + '_' + p);
                if (p === N_CORTE - 1) {{ direcao = -1; }} else if (p === 0) {{ direcao = 1; }}
                p += direcao;
                timerAnimacaoCorte = setTimeout(passo, DURACAO_PASSO_ANIMACAO);
            }}
            passo();
        }}

        function alternarAnimacao() {{
            if (animandoCorte) {{
                pararAnimacaoCorte();
                atualizarLabelBotao(7, 'Corte: OFF', 0);
            }} else {{
                tocarAnimacaoCorte();
                atualizarLabelBotao(7, 'Corte: ON', 0);
            }}
        }}

        // giro continuo da camera em torno do modelo -- comeca sozinho ao
        // carregar a pagina (efeito de apresentacao) e roda enquanto ligado.
        // Botao "Girar" (mesma linha do "Corte") liga/desliga a qualquer
        // momento. Se o usuario arrastar/rolar a cena manualmente o giro
        // para sozinho e o botao sincroniza pra "OFF" (senao a rotacao
        // automatica ficaria brigando com o orbit control do usuario).
        var CAMERA_RAIO_GIRO = Math.sqrt(1.25 * 1.25 + 1.25 * 1.25);
        var CAMERA_Z_GIRO = 1.25;
        var ANGULO_PASSO_GIRO = (2 * Math.PI) / 90;  // 90 passos por volta
        var DURACAO_PASSO_GIRO = 70;  // ms -> ~6.3s por volta completa
        var anguloGiroAtual = Math.atan2(1.25, 1.25);
        var girando = false;
        var timerGiro = null;

        function pararGiro() {{
            if (timerGiro) {{ clearTimeout(timerGiro); timerGiro = null; }}
            girando = false;
        }}

        function tocarGiro() {{
            girando = true;
            function passo() {{
                if (!girando) return;
                anguloGiroAtual = (anguloGiroAtual + ANGULO_PASSO_GIRO) % (2 * Math.PI);
                Plotly.relayout(gd, {{
                    'scene.camera.eye': {{
                        x: CAMERA_RAIO_GIRO * Math.cos(anguloGiroAtual),
                        y: CAMERA_RAIO_GIRO * Math.sin(anguloGiroAtual),
                        z: CAMERA_Z_GIRO,
                    }},
                }});
                timerGiro = setTimeout(passo, DURACAO_PASSO_GIRO);
            }}
            passo();
        }}

        function alternarGiro() {{
            if (girando) {{
                pararGiro();
                atualizarLabelBotao(7, 'Girar: OFF', 1);
            }} else {{
                tocarGiro();
                atualizarLabelBotao(7, 'Girar: ON', 1);
            }}
        }}

        function cancelarGiroPorInteracao() {{
            if (girando) {{
                pararGiro();
                atualizarLabelBotao(7, 'Girar: OFF', 1);
                sincronizarBarra();
            }}
        }}
        gd.addEventListener('mousedown', cancelarGiroPorInteracao);
        gd.addEventListener('touchstart', cancelarGiroPorInteracao);
        gd.addEventListener('wheel', cancelarGiroPorInteracao);

        // menus tematicos (escolha entre opcoes: direcao do corte, cor,
        // tema) continuam com varios botoes -- roteados pela posicao do menu
        // (y), ja que ev.active vem 0/1/2 dentro do grupo. Os liga/desliga
        // de verdade (Solido/Topografia/Pontos de Campo) sao menu de 1
        // botao so (ev.active sempre 0), tratado como alternancia; Corte e
        // Girar dividem a mesma linha (ev.active 0=Corte, 1=Girar).
        gd.on('plotly_buttonclicked', function(ev) {{
            if (typeof ev.active !== 'number' || !ev.menu) return;
            if (Math.abs(ev.menu.y - 0.98) < 0.001) {{
                alternarSolido();
            }} else if (Math.abs(ev.menu.y - 0.88) < 0.001) {{
                irParaEixo(ev.active);  // 0=Leste-Oeste, 1=Oeste-Leste
            }} else if (Math.abs(ev.menu.y - 0.78) < 0.001) {{
                irParaEixo(2 + ev.active);  // 2=Norte-Sul, 3=Sul-Norte
            }} else if (Math.abs(ev.menu.y - 0.58) < 0.001) {{
                aplicarTema(ev.active === 0 ? 'escuro' : 'claro');
            }} else if (Math.abs(ev.menu.y - 0.48) < 0.001) {{
                alternarTopografia();
            }} else if (Math.abs(ev.menu.y - 0.38) < 0.001) {{
                alternarPontosCampo();
            }} else if (Math.abs(ev.menu.y - 0.28) < 0.001) {{
                if (ev.active === 0) {{ alternarAnimacao(); }} else {{ alternarGiro(); }}
            }} else if (Math.abs(ev.menu.y - 0.18) < 0.001) {{
                alternarGeoquimica();
            }}
        }});

        // ---- barra superior (padrao dos demais produtos) ----
        var estilo = document.createElement('style');
        estilo.textContent =
            ':root{{--barra-bg:{MARCA_ROXO_ESCURO};--barra-txt:{MARCA_CINZA_CLARO};--barra-btn:{MARCA_NAVY};--ac:{MARCA_ROXO}}}' +
            '#barra-ferramentas{{padding:6px 14px 2px;' +
            'background:var(--barra-bg);color:var(--barra-txt);border-bottom:2px solid var(--ac);font-family:{MARCA_FONTE};font-size:12px}}' +
            // so as 2 primeiras linhas reservam o espaco dos botoes fixos de idioma/Hub/"?" e do logo (as demais usam a largura toda)
            '#barra-ferramentas .fila{{display:flex;flex-wrap:wrap;gap:4px 12px;align-items:center;margin-bottom:4px}}' +
            '#barra-ferramentas .fila.reserva{{padding-right:232px}}' +
            '#barra-ferramentas h1{{font-size:15px;margin:0 8px 0 0}}#barra-ferramentas h1 b{{color:var(--ac)}}' +
            '#barra-ferramentas .grupo{{display:flex;gap:5px;align-items:center}}' +
            '#barra-ferramentas label{{opacity:.7;text-transform:uppercase;font-size:10px;letter-spacing:.06em}}' +
            '#barra-ferramentas button,#barra-ferramentas select{{background:var(--barra-btn);color:var(--barra-txt);' +
            'border:1px solid var(--ac);border-radius:5px;padding:4px 10px;min-height:28px;min-width:28px;font:inherit;cursor:pointer}}' +
            '#barra-ferramentas button.ativo{{background:var(--ac);color:{MARCA_NAVY}}}' +
            // UX (Fitts): alvo de pelo menos 28 px tambem na barra de ferramentas do Plotly (modebar)
            '.js-plotly-plot .plotly .modebar-btn{{font-size:20px !important;height:28px !important;width:28px !important;padding:4px !important;box-sizing:border-box !important}}' +
            // puxador dos controles deslizantes: 20 px -> 28 px, recentrado (o Plotly posiciona pelo canto superior esquerdo do retangulo)
            '.js-plotly-plot .slider-grip-rect{{width:28px;height:28px;rx:14px;ry:14px;translate:-4px -4px}}' + {UX_CORES_JS};
        document.head.appendChild(estilo);
        var barra = document.createElement('div');
        barra.id = 'barra-ferramentas';
        function el(tag, props) {{ var e = document.createElement(tag); Object.assign(e, props || {{}}); return e; }}
        var filaAtual = null;
        function novaFila(reservar) {{ filaAtual = el('div', {{className: 'fila' + (reservar ? ' reserva' : '')}}); barra.appendChild(filaAtual); return filaAtual; }}
        function grupo(rotulo, itens, cat) {{
            var g = el('div', {{className: 'grupo' + (cat ? ' c-' + cat : '')}});
            g.appendChild(el('label', {{textContent: rotulo}}));
            itens.forEach(function(i) {{ g.appendChild(i); }});
            filaAtual.appendChild(g); return g;
        }}
        function botao(texto, aoClicar) {{ var b = el('button', {{textContent: texto}}); b.onclick = aoClicar; return b; }}
        novaFila(true);   // linha 1: titulo + corte
        filaAtual.appendChild(el('h1', {{innerHTML: '<b>Modelo 3D</b> — Taió Plumbing System'}}));

        // Corte no mesmo vocabulario das outras telas: Sem corte / Leste-Oeste (X) / Norte-Sul (Y) + Inverter lado.
        var meio = Math.floor(N_CORTE / 2);
        var btnSemCorte = botao('Sem corte', function() {{
            if (animandoCorte) {{ pararAnimacaoCorte(); atualizarLabelBotao(7, 'Corte: OFF', 0); }} else {{ irParaEixo(eixoAtual); }}
            sincronizarBarra();
        }});
        var btnCorteX = botao('Leste–Oeste (X)', function() {{ irParaEixo(invCorte ? 1 : 0, meio); sincronizarBarra(); }});
        var btnCorteY = botao('Norte–Sul (Y)', function() {{ irParaEixo(invCorte ? 3 : 2, meio); sincronizarBarra(); }});
        var btnInverter = botao('Inverter lado', function() {{
            var par = (eixoAtual >= 2) ? 2 : 0;
            irParaEixo(par + (invCorte ? 0 : 1), gd.layout.sliders[1].active);
            sincronizarBarra();
        }});
        var btnCorte = botao('Animar corte', function() {{ alternarAnimacao(); sincronizarBarra(); }});
        var botoesEixo = [btnSemCorte, btnCorteX, btnCorteY, btnInverter];
        grupo('Corte', botoesEixo.concat([btnCorte]), 'corte');
        gd.on('plotly_sliderchange', function() {{ setTimeout(sincronizarBarra, 0); }});

        var nomesCor = ['Hipsometria', 'Geologia', 'Satélite'];
        var corAtual = 0;
        function irParaCor(i) {{
            corAtual = i;
            var a = gd.layout.updatemenus[3].buttons[i].args;
            Plotly.restyle(gd, a[0], a[1]);
        }}
        var botoesCor = nomesCor.map(function(txt, i) {{
            return botao(txt, function() {{ irParaCor(i); sincronizarBarra(); }});
        }});
        botoesCor[0].classList.add('ativo');
        novaFila(true);   // linha 2: cor + camadas
        grupo('Fundo', botoesCor, 'fundo');

        var btnSolido = botao('Sólido', function() {{ alternarSolido(); sincronizarBarra(); }});
        var btnTopo = botao('Topografia', function() {{ alternarTopografia(); sincronizarBarra(); }});
        var btnCampo = botao('Campo', function() {{ alternarPontosCampo(); sincronizarBarra(); }});
        var btnGeoq = botao('Geoquímica', function() {{ alternarGeoquimica(); sincronizarBarra(); }});
        // cada elemento estrutural liga/desliga sozinho
        var GRUPOS_EST = [['Falha CPRM', ['Falha (CPRM)']], ['Fratura CPRM', ['Fratura (CPRM)']],
                          ['Falha de campo', ['Falha de campo', 'Falha de campo (rumo)']],
                          ['Lineam. (+)', ['Lineamento positivo']], ['Lineam. (−)', ['Lineamento negativo']]];
        var estadoEst = GRUPOS_EST.map(function() {{ return false; }});
        function alternarEstrutura(i) {{
            estadoEst[i] = !estadoEst[i];
            var ids = []; gd.data.forEach(function(tr, k) {{ if (GRUPOS_EST[i][1].indexOf(tr.name) >= 0) ids.push(k); }});
            ligarCurvas(ids, estadoEst[i]);
        }}
        var btnsEst = GRUPOS_EST.map(function(g, i) {{
            return botao(g[0], function() {{ alternarEstrutura(i); sincronizarBarra(); }});
        }});
        grupo('Camadas', [btnTopo, btnSolido, btnCampo, btnGeoq], 'camadas');
        novaFila(false);  // linha 3 (largura toda): estruturas + vista
        grupo('Estruturas', btnsEst, 'camadas');

        var selExag = el('select', {{title: 'Exagero vertical', 'aria-label': 'Exagero vertical'}});
        [['1', '1×'], ['2', '2×'], ['3', '3× (padrão)'], ['5', '5×'], ['8', '8×']].forEach(function(o) {{
            selExag.appendChild(el('option', {{value: o[0], textContent: o[1], selected: o[0] === '3'}}));
        }});
        var ASPECTO_BASE = JSON.parse(JSON.stringify(gd.layout.scene.aspectratio));
        selExag.onchange = function() {{
            Plotly.relayout(gd, {{'scene.aspectratio': {{x: ASPECTO_BASE.x, y: ASPECTO_BASE.y, z: ASPECTO_BASE.z * parseFloat(selExag.value) / {EXAGERO_Z}}}}});
            lembrar();
        }};
        var btnGiro = botao('Girar', function() {{ alternarGiro(); sincronizarBarra(); }});
        // UX (Hick, Jakob): atalhos de camera, com os mesmos nomes e valores do Panorama 3D; usar um deles para o giro
        var CAMERAS = [['Oblíqua', 1.25, 1.25, 1.25], ['Planta', 0, -0.01, 1.5], ['Perfil O→L', 0, -1.3, 0.2], ['Perfil S→N', -1.3, 0, 0.2]];
        var botoesCamera = CAMERAS.map(function(c) {{
            return botao(c[0], function() {{
                if (girando) pararGiro();
                Plotly.relayout(gd, {{'scene.camera.eye': {{x: c[1], y: c[2], z: c[3]}}, 'scene.camera.up': {{x: 0, y: 0, z: 1}}}});
                sincronizarBarra();
            }});
        }});
        grupo('Câmera', botoesCamera.concat([btnGiro]), 'camera');
        novaFila(false);  // linha 4: exagero, tema e "restaurar padrao"
        grupo('Exagero vertical', [selExag], 'fundo');

        var temaAtual = 'escuro';
        function irParaTema(nome) {{ temaAtual = nome; aplicarTema(nome); }}
        var btnEscuro = botao('Escuro', function() {{ irParaTema('escuro'); sincronizarBarra(); }});
        var btnClaro = botao('Claro', function() {{ irParaTema('claro'); sincronizarBarra(); }});
        grupo('Tema', [btnEscuro, btnClaro], 'fundo');

        // ---- UX (Tesler): lembra a configuracao entre visitas; contador do que difere do padrao ----
        // Nao guarda corte nem giro: a pagina sempre abre com os dois desligados (decisao de projeto, ver comentario do final).
        var CHAVE_CFG = 'tps_cfg_modelo3d_v1', ARM = null, restaurando = false;
        try {{ ARM = window.localStorage; }} catch (e) {{ ARM = null; }}
        function estadoAtual() {{
            var e = {{cor: corAtual, topografia: topografiaAtiva, solido: solidoAtivo, campo: pontosCampoAtivos, geoquimica: geoquimicaAtiva,
                     est: {{}}, exag: selExag.value, tema: temaAtual}};
            estadoEst.forEach(function(v, i) {{ e.est['e' + i] = v; }});
            return e;
        }}
        var PADRAO_CFG = estadoAtual();
        var VALIDOS_CFG = {{'cor': [0, 1, 2], 'exag': ['1', '2', '3', '5', '8'], 'tema': ['escuro', 'claro']}};
        function aplicarEstado(e) {{
            restaurando = true;
            if (e.cor !== corAtual) irParaCor(e.cor);
            if (e.topografia !== topografiaAtiva) alternarTopografia();
            if (e.solido !== solidoAtivo) alternarSolido();
            if (e.campo !== pontosCampoAtivos) alternarPontosCampo();
            if (e.geoquimica !== geoquimicaAtiva) alternarGeoquimica();
            estadoEst.forEach(function(v, i) {{ if (e.est['e' + i] !== v) alternarEstrutura(i); }});
            if (e.exag !== selExag.value) {{ selExag.value = e.exag; selExag.onchange(); }}
            if (e.tema !== temaAtual) irParaTema(e.tema);
            restaurando = false;
            sincronizarBarra();
        }}
        var grpCfg = el('div', {{className: 'grupo'}});
        var btnRestaurar = el('button', {{title: 'Volta cor, camadas, estruturas, exagero e tema ao padrão'}});
        btnRestaurar.onclick = function() {{ aplicarEstado(JSON.parse(JSON.stringify(PADRAO_CFG))); }};
        grpCfg.appendChild(btnRestaurar); grpCfg.style.display = 'none'; filaAtual.appendChild(grpCfg);
        function lembrar() {{
            if (restaurando) return;
            var n = UX.contarAlterados(estadoAtual(), PADRAO_CFG);
            grpCfg.style.display = n ? '' : 'none';
            btnRestaurar.textContent = 'Restaurar padrão (' + n + ')';
            if (!ARM) return;
            if (n) UX.gravarConfig(ARM, CHAVE_CFG, estadoAtual()); else try {{ ARM.removeItem(CHAVE_CFG); }} catch (e) {{ /* sem acesso */ }}
        }}

        function sincronizarBarra() {{
            botoesCor.forEach(function(b, k) {{ b.classList.toggle('ativo', k === corAtual); }});
            btnEscuro.classList.toggle('ativo', temaAtual === 'escuro'); btnClaro.classList.toggle('ativo', temaAtual === 'claro');
            var cl = corteLigado();
            btnSemCorte.classList.toggle('ativo', !cl); btnCorteX.classList.toggle('ativo', cl && eixoAtual < 2);
            btnCorteY.classList.toggle('ativo', cl && eixoAtual >= 2); btnInverter.classList.toggle('ativo', invCorte);
            btnCorte.classList.toggle('ativo', animandoCorte);
            btnGiro.classList.toggle('ativo', girando);
            btnSolido.classList.toggle('ativo', solidoAtivo);
            btnTopo.classList.toggle('ativo', topografiaAtiva);
            btnCampo.classList.toggle('ativo', pontosCampoAtivos);
            btnGeoq.classList.toggle('ativo', geoquimicaAtiva);
            btnsEst.forEach(function(b, i) {{ b.classList.toggle('ativo', estadoEst[i]); }});
            lembrar();
        }}

        gd.parentNode.insertBefore(barra, gd);
        function ajustarTamanho() {{
            gd.style.height = Math.max(400, window.innerHeight - barra.offsetHeight) + 'px';
            // clientWidth (e nao innerWidth): se aparecer barra de rolagem vertical, o grafico nao passa da largura util
            // e nao cria rolagem horizontal; o ResizeObserver da barra refaz a conta quando a rolagem some
            Plotly.relayout(gd, {{height: Math.max(400, window.innerHeight - barra.offsetHeight), width: document.documentElement.clientWidth}});
        }}
        window.addEventListener('resize', ajustarTamanho);
        ajustarTamanho();
        // a barra pode mudar de altura depois (CSS do idioma/Hub chega depois, troca PT/EN muda o texto): refaz a altura do 3D
        if (window.ResizeObserver) {{ new ResizeObserver(function() {{ ajustarTamanho(); }}).observe(barra); }}

        // inicio sempre com corte e giro DESLIGADOS: modelo inteiro (ultimo passo do corte) e slider sincronizado
        irParaEixo(0);
        sincronizarBarra();
        aplicarEstado(UX.lerConfig(ARM, CHAVE_CFG, PADRAO_CFG, VALIDOS_CFG));

        // ---- UX (Fitts, Miller): legenda propria, linhas de 28 px, recolhivel; no lugar da legenda do Plotly (19 px por item) ----
        try {{
            var entradasLeg = UX.entradasLegenda(gd.data);
            var legenda = UXLegenda.montar({{
                entradas: entradasLeg, pai: document.body, observar: barra, aberta: window.innerHeight >= 720,
                topo: function() {{ return barra.offsetHeight; }},
                existe: function(e) {{ return e.indices.some(function(i) {{ return gd.data[i].visible !== false; }}); }},
                oculta: function(e) {{ return e.indices.every(function(i) {{ return ocultasLeg.indexOf(i) >= 0; }}); }},
                alternar: function(e) {{
                    var oculta = e.indices.every(function(i) {{ return ocultasLeg.indexOf(i) >= 0; }});
                    ocultasLeg = ocultasLeg.filter(function(i) {{ return e.indices.indexOf(i) < 0; }});
                    if (!oculta) ocultasLeg = ocultasLeg.concat(e.indices);
                    var l = UX.novoLote();
                    l.restyle({{visible: e.indices.map(function(i) {{
                        return gd.data[i].visible === false ? false : (ocultasLeg.indexOf(i) >= 0 ? 'legendonly' : true); }})}}, e.indices);
                    UX.aplicarLote(Plotly, gd, l);
                }},
            }});
            Plotly.relayout(gd, {{showlegend: false}});   // so esconde a do Plotly depois que a nossa existe (senao fica sem legenda)
        }} catch (erro) {{ if (window.console) console.warn('legenda propria indisponivel, mantida a do Plotly:', erro); }}
        var aviso = document.getElementById('tps-carregando'); if (aviso) aviso.remove();   // aviso de carregamento (ver abaixo)
    }})();
    """

    # auto_play=False: o write_html tocava os quadros do corte sozinho ao abrir e a animacao era interrompida logo depois
    # por irParaEixo(0) (a pagina sempre abre sem corte) -- essa interrupcao era o "Uncaught (in promise) undefined" do console.
    fig.write_html(str(OUT_HTML), include_plotlyjs="inline", full_html=True, post_script=post_script, auto_play=False,
                   default_height="100%", default_width="100%", config={"responsive": True, "displaylogo": False})
    favicon_tags = (
        '<link rel="icon" type="image/png" href="assets/favicon.png?v=2">'
        '<link rel="shortcut icon" href="assets/favicon.ico?v=2">'
        '<link rel="apple-touch-icon" href="assets/apple-touch-icon.png?v=2">'
    )
    html_txt = OUT_HTML.read_text(encoding="utf-8")
    # UX (Doherty): arquivo de ~92 MB; o aviso e a primeira coisa do body, antes do script gigante, e sai quando o modelo esta pronto
    aviso_carregando = (
        '<div id="tps-carregando" role="status" style="position:fixed;inset:0;z-index:99999;display:flex;align-items:center;'
        'justify-content:center;background:#071729;color:#E8EAF0;font:14px system-ui,sans-serif;text-align:center"><div>'
        '<div style="font-size:18px;font-weight:600;margin-bottom:6px">Carregando o modelo 3D…</div>'
        '<div style="opacity:.7">Arquivo grande (≈90 MB): pode levar alguns segundos.</div></div></div>'
        "<script>(function(){try{if(/[?&]lang=en/.test(location.search)||localStorage.getItem('tps_lang')==='en'){"
        "var d=document.getElementById('tps-carregando').firstChild;d.firstChild.textContent='Loading the 3D model…';"
        "d.lastChild.textContent='Large file (≈90 MB): it may take a few seconds.';}}catch(e){}})();</script>"
    )
    html_txt = html_txt.replace("<body>", "<body>" + aviso_carregando, 1)
    html_txt = html_txt.replace('<head><meta charset="utf-8" /></head>', f'<head><meta charset="utf-8" />{favicon_tags}<title>Modelo 3D — Taió Plumbing System</title></head>', 1)
    OUT_HTML.write_text(html_txt, encoding="utf-8")
    sys.path.insert(0, str(Path(__file__).parent)) if 'sys' in globals() else __import__('sys').path.insert(0, str(Path(__file__).parent))
    import tps_i18n  # botao de idioma (PT/EN) e volta ao hub
    # UX (Fitts): a barra reserva o espaco dos botoes fixos de idioma/Hub/"?" e do logo, senao eles cobrem "Animar corte"
    tps_i18n.injetar(OUT_HTML, css="#tps-i18n-box button{min-height:28px;min-width:28px}")
    print(f"\nSalvo em: {OUT_HTML}")


if __name__ == "__main__":
    main()
