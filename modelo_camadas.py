"""Modelo das camadas sedimentares de Taio (espessura variavel + rejeito das falhas), compartilhado pela Secao 2D livre (JavaScript)
e pelo Modelo 3D (Python). A copia mestre e esta (sec2d/); mod3d/ guarda uma copia identica + modelo_camadas_dados.json.

O que e DADO e o que e HIPOTESE (a interface repete isso):
  - tendencia de espessura por unidade = regressao dos 11 pocos ANP contra E e N; so entra quem tem R2 >= 0,5 (hoje: Rio Bonito). DADO.
  - variacao local = soma de 4 ondas suaves, 10 % da espessura (6 % no Irati). HIPOTESE, nao e dado.
  - perto da superficie (0-120 m de profundidade) o contato segue o mapa: a variacao so cresce com a profundidade.
  - rejeito das falhas da CPRM (>= 2 km): HIPOTESE, ajustavel (0-40 m, padrao 10 m). Nao existe rejeito medido.
    Campo de deslocamento vertical de cada falha: degrau de largura ~150 m, maximo no meio da falha (zero nas pontas),
    cresce com o comprimento (satura em 6 km) e se apaga a ~1,5 km da falha (flexura/arrasto).
    Bloco a esquerda do vetor do tracado desce (convencao); `flip` inverte.

Uso:  python modelo_camadas.py   ->  modelo_camadas_dados.json   (precisa do ambiente do projeto: planilha de pocos e GPKG da CPRM)
"""
import json
from pathlib import Path

import numpy as np

AQUI = Path(__file__).parent
ARQ_DADOS = AQUI / "modelo_camadas_dados.json"

PAR = dict(
    ondas=[[14300, 0.35, 0.45], [9300, 1.32, 0.28], [6100, 2.28, 0.17], [3900, 3.50, 0.10]],   # [comprimento de onda (m), direcao (rad), peso]
    amp=[0.10, 0.10, 0.06, 0.10, 0.10],     # variacao local HIPOTETICA (fracao da espessura nominal); Irati menor (constante no Criciuma)
    w_prof=120.0,                           # m: profundidade em que a variacao chega a 100 %
    arrasto=150.0,                          # m: largura do degrau da falha
    env=1500.0,                             # m: alcance da flexura
    lmin=2000.0, lsat=6000.0,               # m: falha minima que desloca / comprimento em que o rejeito satura
    membros_rb=[["Siderópolis", 0.45], ["Paraguaçu", 0.32], ["Triunfo", 0.23]],   # de cima p/ baixo; medias do relatorio Criciuma (CPRM)
    membros_ir=[["Assistência", 0.55], ["Taquaral", 0.45]],                         # ~30 m de 55 m (Costa, 2015)
    rejeito_padrao=10.0,
)


# ---------------------------------------------------------------------------------------------------------------- dados
def tendencias_pocos(mestrado):
    import pandas as pd
    caminho = Path(mestrado) / "2_Banco_de_Dados" / "dados_base" / "pocos_ANP_isolados.xlsx"
    if not caminho.exists():
        return {}
    xl = pd.read_excel(caminho, sheet_name=None)
    res, top = xl["Resumo"].set_index("Poco"), xl["Topos_unidades"]
    E, N = res["E_utm22s"] / 1000.0, res["N_utm22s"] / 1000.0
    saida = {}
    for cod, nome in {"Fm_Irati": "Irati", "Fm_Palermo": "Palermo", "Fm_RioBonito": "Rio Bonito"}.items():
        y = top[top["unidade"] == cod].set_index("Poco")["espessura_m"].reindex(res.index)
        ok = y.notna()
        A = np.c_[np.ones(ok.sum()), E[ok] - 620.0, N[ok] - 6990.0]
        c, *_ = np.linalg.lstsq(A, y[ok].values, rcond=None)
        r2 = 1 - ((y[ok] - A @ c) ** 2).sum() / ((y[ok] - y[ok].mean()) ** 2).sum()
        saida[nome] = dict(gx=round(float(c[1]), 3), gy=round(float(c[2]), 3), r2=round(float(r2), 2), n=int(ok.sum()),
                           min=float(y[ok].min()), med=float(y[ok].median()), max=float(y[ok].max()), usar=bool(r2 >= 0.5))
    return saida


def carregar_estruturas(gpkg, janela):
    """[x1, y1, x2, y2, tipo(0 falha/1 fratura), id, comprimento_m, u1, u2] -- u = posicao 0-1 ao longo da estrutura inteira."""
    import geopandas as gpd
    from shapely.geometry import Point
    g = gpd.read_file(gpkg, layer="estrutura")
    g = g[g["categoria"].isin(["Falha", "Fratura"])]
    saida, fid = [], 0
    for row in g.itertuples():
        subs = [row.geometry] if row.geometry.geom_type == "LineString" else list(getattr(row.geometry, "geoms", []))
        for sub in subs:
            if sub.geom_type != "LineString" or sub.length < 1:
                continue
            fid += 1
            comp = sub.length
            inter = sub.intersection(janela)
            for parte in ([inter] if inter.geom_type == "LineString" else list(getattr(inter, "geoms", []))):
                if parte.geom_type == "LineString" and parte.length > 50:
                    c = list(parte.coords)
                    for a, b in zip(c[:-1], c[1:]):
                        ua = sub.project(Point(a[0], a[1])) / comp
                        ub = sub.project(Point(b[0], b[1])) / comp
                        saida.append([round(a[0]), round(a[1]), round(b[0]), round(b[1]), 0 if row.categoria == "Falha" else 1,
                                      fid, round(comp), round(ua, 3), round(ub, 3)])
    return saida


def gerar_dados(S):
    """S = modulo gerar_secao_interativa (caminhos e janela do modelo)."""
    from shapely.geometry import box
    janela = box(S.X_MIN - 3000, S.Y_MIN - 3000, S.X_MAX + 3000, S.Y_MAX + 3000)
    est = carregar_estruturas(S.GEOLOGIA_REGIONAL_GPKG, janela) if S.GEOLOGIA_REGIONAL_GPKG.exists() else []
    return dict(par=PAR, pocos=tendencias_pocos(S.MESTRADO), estruturas=est,
                centro=[(S.X_MIN + S.X_MAX) / 2, (S.Y_MIN + S.Y_MAX) / 2])


def carregar(arquivo=ARQ_DADOS):
    return json.loads(Path(arquivo).read_text(encoding="utf-8"))


# ------------------------------------------------------------------------------------------------------------- modelo
def suave(v):
    v = np.clip(v, 0.0, 1.0)
    return v * v * (3 - 2 * v)


def campo_local(k, x, y, par=PAR):
    v = 0.0
    for j, (lam, ang0, peso) in enumerate(par["ondas"]):
        ang = ang0 + k * 0.83
        fase = 2 * np.pi * ((k * 0.37 + j * 0.61) % 1)
        v = v + peso * np.sin(2 * np.pi * (x * np.cos(ang) + y * np.sin(ang)) / lam + fase)
    return v


def variacao(k, x, y, dados, prof, nomes):
    """Variacao (m) da espessura da unidade k (0 = Teresina ... 4 = Rio Bonito)."""
    par, nom = dados["par"], prof[k + 1] - prof[k]
    po = dados["pocos"].get(nomes[k])
    v = 0.0
    if po and po["usar"]:
        cx, cy = dados["centro"]
        v = po["gx"] * (x - cx) / 1000.0 + po["gy"] * (y - cy) / 1000.0
    return v + par["amp"][k] * nom * campo_local(k, x, y, par)


def agrupar_faltas(dados):
    """Falhas (tipo 0) com comprimento >= lmin, cada uma com seus segmentos."""
    grupos = {}
    for e in dados["estruturas"]:
        if e[4] != 0 or e[6] < dados["par"]["lmin"]:
            continue
        grupos.setdefault(e[5], dict(L=e[6], segs=[])).setdefault("segs", []).append(e)
    for g in grupos.values():
        g["segs"] = np.array([[e[0], e[1], e[2], e[3], e[7], e[8]] for e in g["segs"]], float)
    return list(grupos.values())


def deslocamento(x, y, dados, rej, flip=False, faltas=None):
    """Deslocamento vertical (m, positivo = contato desce) causado pelas falhas, nos pontos (x, y)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    des = np.zeros(x.shape)
    if rej <= 0:
        return des
    par = dados["par"]
    faltas = agrupar_faltas(dados) if faltas is None else faltas
    for f in faltas:
        melhor = np.full(x.shape, np.inf)
        ds = np.zeros(x.shape)
        u = np.zeros(x.shape)
        for x1, y1, x2, y2, ua, ub in f["segs"]:
            fx, fy = x2 - x1, y2 - y1
            l2 = fx * fx + fy * fy or 1.0
            t = np.clip(((x - x1) * fx + (y - y1) * fy) / l2, 0, 1)
            dx, dy = x - (x1 + fx * t), y - (y1 + fy * t)
            d2 = dx * dx + dy * dy
            melhor_aqui = d2 < melhor
            lado = np.sign(fx * (y - y1) - fy * (x - x1))
            ds = np.where(melhor_aqui, lado * np.sqrt(d2), ds)
            u = np.where(melhor_aqui, ua + (ub - ua) * t, u)
            melhor = np.where(melhor_aqui, d2, melhor)
        T = rej * np.sqrt(np.maximum(0, 4 * u * (1 - u))) * min(1.0, f["L"] / par["lsat"])
        des += (-1 if flip else 1) * T * 0.5 * np.tanh(ds / par["arrasto"]) * np.exp(-(ds / par["env"]) ** 2)
    return des


def contatos(x, y, z, tilt, prof, nomes, dados, rej=None, flip=False, vari=True, faltas=None):
    """Cotas dos 6 contatos (0 = relevo ... 5 = base do Rio Bonito) nos pontos (x, y); z = relevo, tilt = plano regional."""
    par = dados["par"]
    rej = par["rejeito_padrao"] if rej is None else rej
    x, y, z, tilt = (np.asarray(a, float) for a in (x, y, z, tilt))
    des = deslocamento(x, y, dados, rej, flip, faltas)
    c, acum = [z], 0.0
    for m in range(1, 6):
        nom = tilt - prof[m]
        if vari:
            acum = acum + variacao(m - 1, x, y, dados, prof, nomes)
        w = suave((z - nom) / par["w_prof"]) if vari else 0.0
        v = np.minimum(nom - acum * w - des, z)
        if m > 1:
            v = np.where(c[m - 1] < z, np.minimum(v, c[m - 1] - 3), v)
        c.append(v)
    return c


if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(AQUI))
    import gerar_secao_interativa as S
    d = gerar_dados(S)
    ARQ_DADOS.write_text(json.dumps(d, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    nf = len({e[5] for e in d["estruturas"] if e[4] == 0 and e[6] >= PAR["lmin"]})
    print(f"Salvo: {ARQ_DADOS} ({ARQ_DADOS.stat().st_size / 1e3:.0f} kB) · {len(d['estruturas'])} segmentos · {nf} falhas >= 2 km · pocos: {list(d['pocos'])}")


# ------------------------------------------------------------------------------------------------------ utilitarios de grade
# (usados pelos zooms, pelo dashboard e pelo regional: mesmo modelo, sem repetir a conta em cada produto)
PLANO_REGIONAL = (1053.5, 0.01034, 592300.0, -0.00025, 7015058.8)   # Z_REF_TILT, TREND_A, TREND_X0, TREND_B, TREND_Y0
PROF_PADRAO = [0.0, 350.0, 430.0, 485.0, 585.0, 854.0]
NOMES_PADRAO = ["Teresina", "Serra Alta", "Irati", "Palermo", "Rio Bonito"]


def plano(x, y):
    z0, a, x0, b, y0 = PLANO_REGIONAL
    return z0 + a * (np.asarray(x, float) - x0) + b * (np.asarray(y, float) - y0)


def contatos_grade(x, y, z, dados=None, rej=None, flip=False, vari=True, faltas=None):
    """Os 6 contatos (0 = relevo ... 5 = base do Rio Bonito) em qualquer grade/pontos, pelo mesmo modelo da secao 2D livre."""
    dados = carregar() if dados is None else dados
    faltas = agrupar_faltas(dados) if faltas is None else faltas
    return list(contatos(x, y, z, plano(x, y), PROF_PADRAO, NOMES_PADRAO, dados, rej=rej, flip=flip, vari=vari, faltas=faltas))


_CACHE_HMIN = {}


def h_minimo_poligono(geom, elevacao_fn, passo=100.0):
    """Menor cota do relevo RELATIVA AO PLANO regional (h = z - plano) dentro e no contorno de um poligono de soleira.
    Soleira paralela ao acamamento: base da lamina = plano + h_min (espessura MINIMA para aflorar no poligono todo, NAO medida)."""
    from shapely import contains_xy
    chave = (geom.wkb, passo)
    if chave in _CACHE_HMIN:
        return _CACHE_HMIN[chave]
    x0, y0, x1, y1 = geom.bounds
    gx, gy = np.meshgrid(np.arange(x0, x1 + passo, passo), np.arange(y0, y1 + passo, passo))
    dentro = contains_xy(geom, gx, gy)
    partes = [geom] if geom.geom_type == "Polygon" else list(geom.geoms)
    px = list(gx[dentro]) + [c[0] for p in partes for r in [p.exterior, *p.interiors] for c in r.coords]
    py = list(gy[dentro]) + [c[1] for p in partes for r in [p.exterior, *p.interiors] for c in r.coords]
    h = min(float(elevacao_fn(x, y)) - float(plano(x, y)) for x, y in zip(px, py))
    _CACHE_HMIN[chave] = h
    return h


def base_soleira_pontos(x, y, geoms, elevacao_fn, c2, des, espessura_min=27.0, z=None):
    """Base (cota) da lamina de soleira em pontos (x, y): para cada poligono em `geoms`, plano + h_min - des, nunca abaixo do topo do Irati (c2)
    e com pelo menos `espessura_min` sob o relevo z. Fora de todos os poligonos devolve c2 (valor nao usado)."""
    from shapely import contains_xy
    x, y = np.asarray(x, float), np.asarray(y, float)
    z = np.full(x.shape, np.inf) if z is None else np.asarray(z, float)
    base = np.array(c2, float, copy=True)
    for g in geoms:
        for p in ([g] if g.geom_type == "Polygon" else list(g.geoms)):
            m = contains_xy(p, x, y)
            if m.any():
                hm = h_minimo_poligono(p, elevacao_fn)
                base = np.where(m, np.minimum(np.maximum(plano(x, y) + hm - des, c2), z - espessura_min), base)
    return base
