# Modelo 3D interativo — Taió

**Versão 1.0** · Projeto *Taió Plumbing System* (Mestrado em Geologia, UFSC)

🔗 **Acesso:** <https://tplumbingsystem.github.io/TPS_MOD3D/viewer_3d_taio.html>

Modelo 3D interativo (Plotly, HTML autônomo) do “cubão” estilizado da área de Taió: relevo real, formações sedimentares,
depósito quaternário e os corpos intrusivos (soleiras e diques) em volume, com ferramenta de corte.

## Funcionalidades

**Barra superior**
- **Corte** em quatro direções (Leste → Oeste, Oeste → Leste, Norte → Sul, Sul → Norte), com controle deslizante da posição do corte; botão **Animar corte**.
- **Cor:** hipsometria, geologia (mapa geológico drapeado) ou satélite.
- **Camadas:** Topografia, Sólido (exibe o bloco inteiro, sem recorte), Campo (pontos de campo) e Geoquímica (Alto/Baixo-Ti).
- **Estruturas** (cada uma liga/desliga sozinha): falha CPRM, fratura CPRM, falha de campo (traço de rumo sobre a superfície) e lineamentos positivo/negativo.
- **Vista:** giro automático (Girar) e exagero vertical (1×, 2×, 3×, 5× ou 8×; padrão 3×).
- **Tema** escuro/claro. O modelo abre inteiro, com corte e giro desligados.
- Controle deslizante de **opacidade** da topografia e legenda de unidades.

## Dados e métodos

- **Relevo:** MDE de drone reamostrado em malha regular; **satélite** Esri reprojetado para UTM.
- **Unidades:** empilhamento por plano de mergulho regional + espessuras por unidade, com erosão pelo relevo real; paredes do bloco mostram a sequência estratigráfica nas faces de corte.
- **Soleiras e diques:** polígonos da litologia atualizada extrudados em sólido (base da soleira = topo da Serra Alta, espessura mínima de 27 m).
- **Geologia:** decalques vetoriais dos polígonos (6 unidades + quaternário + soleira + dique) drapeados no relevo.
- **Corte:** cada posição é um estado pré-calculado (4 modos × 9 posições) que mantém a caixa e a escala fixas.

## Modelo Plumbing System

O modelo fotorealista do sistema intrusivo **saiu deste repositório** e agora tem o seu próprio: <https://github.com/Thubaraleii/modelo_plumbing_system> (página: <https://thubaraleii.github.io/modelo_plumbing_system/modelo_plumbing_system.html>).

## Idioma e navegação

- **Idioma:** o botão **EN / PT**, ao lado do logotipo, alterna a interface entre português e inglês em tempo real (menus, legendas, dicas, popups, rótulos e textos 3D). O padrão é **sempre o português**; o inglês vale na página aberta com `?lang=en`, parâmetro que o botão e os links entre as páginas repassam.
- **Hub:** o botão **← Hub** volta à página inicial do projeto, mantendo o idioma.
- **Tradução:** feita no navegador por dicionário (`tps_i18n_dict.py`, embutido na página por `tps_i18n.py` ao gerar o HTML). Dados de origem em português (por exemplo, descrições de campo e nomes próprios de unidades) permanecem no idioma original.

## Uso

Abra `viewer_3d_taio.html` no navegador (o arquivo é grande, ~90 MB) ou acesse a versão publicada. Arraste para orbitar, role para ampliar; use o controle deslizante inferior para o corte.

## Regenerar os produtos

O repositório contém o HTML publicado e o script gerador. Para regenerar é necessário o conjunto de dados do projeto
(modelo digital de elevação, litologia, pontos de campo, lineamentos, poços), que **não é distribuído** neste repositório.

```bash
python gerar_visualizador_3d.py
```

Dependências Python: `geopandas`, `numpy`, `pandas`, `plotly`, `rasterio`, `scipy`, `shapely`, `contextily`, `pillow`.

`gerar_visualizador_3d.py` também funciona como biblioteca de dados e construtores de sólidos, reutilizada pelo Zoom 3D.

## Estrutura

```
viewer_3d_taio.html             produto gerado
gerar_visualizador_3d.py        gerador e biblioteca
assets/                         logotipo e ícones
```

## Referências

1. Müller, C. (2018). *Caracterização petrográfica e geoquímica de rochas intrusivas do Grupo Serra Geral no município de Taió, Santa Catarina, Brasil*. Trabalho de Conclusão de Curso (Geologia), Universidade Federal de Santa Catarina, Florianópolis. Orientador: B. L. Waichel; coorientador: L. Del Mouro.
2. Milani, E. J.; Melo, J. H. G.; Souza, P. A.; Fernandes, L. A.; França, A. B. (2007). Bacia do Paraná. *Boletim de Geociências da Petrobras*, 15(2), 265–287.
3. Schneider, R. L.; Mühlmann, H.; Tommasi, E.; Medeiros, R. A.; Daemon, R. F.; Nogueira, A. A. (1974). Revisão estratigráfica da Bacia do Paraná. In: *Anais do 28º Congresso Brasileiro de Geologia*, Porto Alegre, SBG, 1, 41–65.
4. Frank, H. T.; Gomes, M. E. B.; Formoso, M. L. L. (2009). Review of the areal extent and the volume of the Serra Geral Formation, Paraná Basin, South America. *Pesquisas em Geociências*, 36(1), 49–57.
5. Peate, D. W. (1997). The Paraná–Etendeka Province. In: Mahoney, J. J.; Coffin, M. F. (eds.), *Large Igneous Provinces*. AGU Geophysical Monograph 100, 217–245.
6. Plotly Technologies Inc. (2015). **Collaborative data science** (Plotly.js). Montréal. <https://plot.ly>
7. CPRM/SGB — Serviço Geológico do Brasil. **Geologia e Recursos Minerais do Estado de Santa Catarina — Mapa Geológico 1:500.000 (SIG SC)**. <https://geosgb.sgb.gov.br>
8. Harris, C. R. et al. (2020). Array programming with NumPy. *Nature*, 585, 357–362.
9. Virtanen, P. et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods*, 17, 261–272.
10. Jordahl, K. et al. **GeoPandas**. Zenodo. <https://geopandas.org>; Gillies, S. et al. **Shapely** e **Rasterio**. <https://github.com/shapely/shapely>, <https://github.com/rasterio/rasterio>.

## Licença e uso

- **Código** (scripts de geração e JavaScript das páginas): licença **MIT** — ver [`LICENSE`](LICENSE).
- **Produtos gerados** (HTML, figuras, tabelas derivadas): **CC BY 4.0** — uso, adaptação e redistribuição permitidos com atribuição ao autor.
- **Dados de terceiros** incorporados mantêm as licenças e os termos das fontes originais (tabela em *Créditos e fontes de dados*).
- Os modelos são **interpretativos** e dependem da qualidade e da densidade dos dados de entrada; **não substituem** estudo geológico, hidrogeológico ou geotécnico de detalhe, nem devem ser usados como base única para decisões de engenharia, perfuração ou licenciamento.
- Fornecido “como está”, sem garantias de qualquer tipo.

Bibliotecas e ferramentas de terceiros, com suas licenças: [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).

## Créditos e fontes de dados

| Fonte | Uso | Termos |
|---|---|---|
| Levantamento de campo do autor | Pontos, estruturas, lineamentos e MDE de drone | CC BY 4.0 (autor) |
| Geoquímica de rocha total — LABLAM/UFSC, com participação do autor e de Caroline Müller | Amostras e classificação Alto/Baixo-Ti; 17 amostras publicadas em Müller (2018), analisadas no Acme Analytical Laboratories (Vancouver) | Citar Müller (2018) junto com este projeto |
| CPRM/SGB — Mapa Geológico de Santa Catarina 1:500.000 (SIG SC) | Geologia, falhas, fraturas e diques | Dados abertos CPRM/SGB — citar a fonte |
| Esri World Imagery | Imagem de satélite | Termos da Esri. Tiles © Esri — Source: Esri, i-cubed, USDA, USGS, AEX, GeoEye, Getmapping, Aerogrid, IGN, IGP, UPR-EGP, and the GIS User Community |
| Texturas de rocha geradas por inteligência artificial | Aparência das rochas no modelo 3D | Ilustrativas; não são fotografias das rochas da área |

## Agradecimentos

A **Caroline Müller**, pelos dados de laboratório do LABLAM/UFSC, produzidos com a participação dela e do autor. Segundo Müller (2018), as saídas de campo, as análises químicas e as lâminas daquele trabalho tiveram apoio financeiro da Repsol.

## Como citar

> JESUS, A. H. de. **Modelo 3D interativo — Taió**, versão 1.0. 2026. Projeto *Taió Plumbing System* — Mestrado em Geologia, UFSC. Disponível em: <https://tplumbingsystem.github.io/TPS_MOD3D/viewer_3d_taio.html>.

## Autoria

**Afonso Henrique de Jesus** — Mestrado em Geologia, Universidade Federal de Santa Catarina (UFSC).
Projeto: *Architecture and Geochemical Evolution of the Taió Intrusive Plumbing System* (Taió, SC — Bacia do Paraná).

## Camadas sedimentares: espessura variável e rejeito das falhas (dez/2026)

As camadas deixaram de ser um pacote plano-paralelo. `modelo_camadas.py` (a cópia mestre fica em `sec2d/`, junto da Seção 2D livre, que usa o mesmo cálculo em JavaScript; os dois batem em 0,004 m) calcula os 6 contatos com:

- **tendência de espessura MEDIDA nos poços ANP** (só o Rio Bonito entra: R² 0,82, engrossa para E–NE);
- **variação local HIPOTÉTICA** (10 % da espessura, 6 % no Irati), que só cresce com a profundidade: perto da superfície o contato segue o mapa;
- **rejeito HIPOTÉTICO das falhas da CPRM** (≥ 2 km; só 2 caem na janela do modelo): degrau com arrasto, máximo no meio da falha e zero nas pontas. Fixo em 10 m neste visualizador (`rejeito_padrao` em `modelo_camadas.py`); a Seção 2D livre deixa escolher de 0 a 40 m.

Os dados vão em `modelo_camadas_dados.json` (gerado pela Seção 2D livre: `python modelo_camadas.py` em `sec2d/`). O piso das soleiras e dos diques usa os mesmos contatos. Os membros do Rio Bonito e do Irati (linhas na Seção 2D livre) ainda não entram no 3D. Nada disso altera as cores das unidades.

## Nota sobre precisão numérica (28/12/2026)
As coordenadas das superfícies e dos corpos (x, y, z) são gravadas em **float32** para o arquivo caber com folga no limite do GitHub (93 MB → 58 MB). Em UTM o erro máximo medido numa amostra foi de ~0,25 m (em y; em x 0,03 m; em z < 0,001 m), muito abaixo da precisão dos dados de origem; as pontas dos quadros de corte também deixaram de repetir x/y quando idênticos aos da figura inicial. Os dados de origem não foram alterados.
