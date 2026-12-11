# Colapso Progressivo em Pórticos Metálicos SMRF (MAC-034 · Tema 03)

**Disciplina:** MAC-034: Métodos Computacionais Aplicados (UFJF · 2026.3)  
**Tema:** Tema 03: Colapso Progressivo em Pórticos  
**Autores:** Renan Gomide, Pedro Alexandre, Gabriella Cruz e Silva, Isabela Salvador  

Este repositório consolida a entrega final (**Etapa 4: Comunicar**) do projeto de modelagem não linear, automatização em Python e otimização estrutural de um pórtico metálico plano SMRF de 8 pavimentos e 4 vãos (Naghavi & Tavakoli, 2021; Jin & El-Tawil, 2005) submetido à remoção súbita de pilares segundo as diretrizes GSA (2013/2016), desenvolvido no **Abaqus Learning Edition 2025**.

---

## Resumo dos Resultados Principais

| Indicador | Modelo Inicial (Perfis W AISC) | Modelo Otimizado (`h_v = 0,631 m`, `h_p = 0,330 m`) | Variação |
| :--- | :---: | :---: | :---: |
| Massa objetivo `M(x)` (pior caso: `C11` / `C11_NC`) | 84.055,5 kg | 83.265,7 kg | −789,8 kg (−0,94%) |
| Massa nos cenários `C12` / `C12_NC` | 83.655,9 kg | 82.340,4 kg | −1.315,5 kg (−1,57%) |
| Tensão máxima em `λ = 1` (cenário ativo `C11_NC`) | 260,2 MPa | 287,0 MPa (`≤ 288 MPa`) | +10,32% (folga 0,34%) |
| Fator de carga último `λ_sev` (`θ = 0,25 rad`, pior caso) | 2,88 (`C12`) | 2,50 (`C12`) | −13,24% (`≫ 1,0`) |
| Deslocamento vertical `δ` em `λ = 1` (pior caso `C11`) | 85,4 mm | 98,3 mm | +15,04% |
| Taxa de convergência das simulações (Etapas 2 e 3) | 16 + 116 + 8 = 140 simulações | 100% convergidas | 0 falhas |

---

## Estrutura da Pasta `Entrega_Etapa4/`

```text
Entrega_Etapa4/
├── README.md                                  # Guia completo de reprodutibilidade
├── 01_modelo_abaqus/
│   ├── modelo_base_v3.cae                     # Modelo-base oficial (5 modelos, B21 n=8, 541 nós)
│   ├── modelo_otimizado.cae                   # Modelos finais conferidos (INICIAL_* e OTIMO_*)
│   └── inp/
│       ├── pushdown_c11_NC.inp                # Entrada texto Abaqus: C11 sem NLGEOM
│       ├── pushdown_c11_WC.inp                # Entrada texto Abaqus: C11 com NLGEOM
│       ├── pushdown_c12_NC.inp                # Entrada texto Abaqus: C12 sem NLGEOM
│       └── pushdown_c12_WC.inp                # Entrada texto Abaqus: C12 com NLGEOM
├── 02_scripts_python/
│   ├── build_modelo_base_v3.py                # Reconstrução do modelo-base v3 via Abaqus CLI
│   ├── etapa2_automacao.py                    # Automação paramétrica em lote (noGUI)
│   ├── parametros.csv                         # Tabela de entrada da bateria da Etapa 2
│   ├── etapa3_otimizacao.py                   # Estudo paramétrico 4x3 + Nelder-Mead com cache
│   ├── etapa3_graficos.py                     # Geração das 6 figuras e 2 tabelas da Etapa 3
│   └── rodar_etapa3.bat                       # Atalho Windows para executar Etapa 3 + gráficos
├── 03_resultados/
│   ├── etapa1_figuras/                        # 5 figuras PNG de validação da Etapa 1
│   ├── etapa2/
│   │   └── resultados_etapa2.csv              # 16 simulações da bateria de validação (Etapa 2)
│   └── etapa3/
│       ├── etapa3_historico.csv               # Histórico completo das 34 avaliações (Etapa 3)
│       ├── etapa3_cache.csv                   # Cache das 116 simulações únicas convergidas
│       ├── etapa3_log.txt                     # Registro cronológico da execução da Etapa 3
│       └── figuras_etapa3/                    # 6 gráficos PNG + tabela_comparacao.csv + tabela_estudo_parametrico.csv
└── 04_relatorio/
    └── Relatorio_Final_MAC034_Tema03.pdf      # Relatório Técnico Final (7 páginas)
```

---

## Requisitos de Software e Bibliotecas

1. **Abaqus/CAE Learning Edition 2025** (ou versão superior do Abaqus com comando `abaqus` disponível no `PATH` do sistema ou via `C:\SIMULIA\Commands\abaqus.bat`).
2. **Python 3.12** (instalado fora do Abaqus) para geração de gráficos e pós-processamento tabular.
3. **Bibliotecas Python** utilizadas em `etapa3_graficos.py`:

```bash
pip install numpy pandas matplotlib
```

---

## Guia de Reprodutibilidade Passo a Passo

### Etapa 1: Modelo-Base e Validação

Para reconstruir o arquivo `modelo_base_v3.cae` (contendo `Portico_Intact`, `Portico_C12_NC`, `Portico_C12_WC`, `Portico_C11_NC` e `Portico_C11_WC`) a partir do zero em modo *headless*:

```bat
cd 02_scripts_python
abaqus cae noGUI=build_modelo_base_v3.py
```

**Compatibilidade entre versões do Abaqus:** caso o arquivo `.cae` apresente incompatibilidade em uma versão diferente do Abaqus, utilize os arquivos de entrada em texto puro localizados em `01_modelo_abaqus/inp/` para submeter diretamente os quatro cenários *pushdown*:

```bat
cd 01_modelo_abaqus\inp
abaqus job=pushdown_c12_WC input=pushdown_c12_WC.inp interactive
abaqus job=pushdown_c12_NC input=pushdown_c12_NC.inp interactive
abaqus job=pushdown_c11_WC input=pushdown_c11_WC.inp interactive
abaqus job=pushdown_c11_NC input=pushdown_c11_NC.inp interactive
```

### Etapa 2: Automatização Paramétrica em Python

O script `etapa2_automacao.py` lê o modelo-base `modelo_base_v3.cae` e a tabela `parametros.csv`, gera automaticamente novos perfis `IProfile` com as alturas especificadas para `BEAMS_DAMAGED_BAYS*` e `COLS_ADJACENT*`, submete os jobs em lote, verifica convergência pelo `.sta` e exporta `resultados_etapa2.csv`.

1. Copie `01_modelo_abaqus\modelo_base_v3.cae` para a mesma pasta de `02_scripts_python\` (ou mantenha a estrutura original com `..\02_modelo_base\modelo_base_v3.cae`).
2. Execute no terminal:

```bat
cd 02_scripts_python
abaqus cae noGUI=etapa2_automacao.py
```

Para testar novas configurações, edite `parametros.csv` informando `id,h_vigas_m,h_pilares_m` (use `ORIGINAL` para preservar os perfis W do modelo-base ou um valor em metros dentro dos limites `h_v in [0.40, 0.95]` e `h_p in [0.33, 0.60]`).

### Etapa 3: Estudo Paramétrico, Otimização Nelder-Mead e Gráficos

1. Copie `01_modelo_abaqus\modelo_base_v3.cae` para a pasta de execução (por exemplo, `02_scripts_python\`).
2. **Uso do cache (`etapa3_cache.csv`):** se desejar reproduzir imediatamente a trajetória completa e gerar `modelo_otimizado.cae` em cerca de 3 a 4 minutos (executando apenas as 8 simulações de verificação final), copie também `03_resultados\etapa3\etapa3_cache.csv` para a mesma pasta antes de rodar. Caso queira reexecutar todas as 116 simulações do zero no Abaqus (~40 minutos), basta iniciar sem o arquivo `etapa3_cache.csv`. Se a execução for interrompida no meio, rode novamente o comando e o script retomará automaticamente do ponto salvo no cache.
3. Execute o fluxo completo (otimização + gráficos) via atalho Windows:

```bat
cd 02_scripts_python
rodar_etapa3.bat
```

Ou execute as duas etapas separadamente:

```bat
abaqus cae noGUI=etapa3_otimizacao.py
python etapa3_graficos.py
```

Os arquivos gerados são `etapa3_historico.csv`, `etapa3_cache.csv`, `etapa3_log.txt`, `modelo_otimizado.cae` e a pasta `figuras_etapa3/` (contendo os 6 gráficos PNG, `tabela_estudo_parametrico.csv` e `tabela_comparacao.csv`).

#### Como Personalizar os Parâmetros da Otimização

No **Bloco 2** de `02_scripts_python/etapa3_otimizacao.py`, é possível ajustar diretamente:

- `HV_NIVEIS`: lista de alturas das vigas (em metros) para a grade fatorial (padrão `[0.50, 0.60, 0.70, 0.85]`).
- `HP_NIVEIS`: lista de alturas dos pilares adjacentes (em metros) para a grade fatorial (padrão `[0.33, 0.45, 0.60]`).
- `H_LIM`: dicionário com os limites inferior e superior das variáveis de projeto (padrão `{'vigas': (0.40, 0.95), 'pilares': (0.33, 0.60)}`).
- `MAX_AVAL_OTIM`: número máximo de avaliações do algoritmo Nelder-Mead, cada uma correspondendo aos 4 cenários de colapso (padrão `30`).
- `GERAR_ODB_FINAL`: booleano (`True` por padrão) que controla se as 8 simulações finais de conferência (`INICIAL_*` e `OTIMO_*`) serão reexecutadas e gravadas com seus `.odb` em `runs_etapa3/` e `modelo_otimizado.cae`.
