# -*- coding: utf-8 -*-
"""
ETAPA 3 - graficos e comparacao (rodar com Python comum, NAO no Abaqus)
    pip install pandas numpy matplotlib
    python etapa3_graficos.py

Le  etapa3_historico.csv  (gerado por etapa3_otimizacao.py) e salva em figuras_etapa3/:
    fig1_parametrico_sigma.png     sigma_max x h_vigas (por h_pilares), um painel por cenario
    fig2_parametrico_massa.png     massa x h_vigas (por h_pilares)
    fig3_influencia.png            efeito de cada variavel nas respostas
    fig4_espaco_projeto.png        superficie ajustada, regiao viavel e trajetoria da otimizacao
    fig5_evolucao_otimizacao.png   evolucao da funcao objetivo, restricao e variaveis
    fig6_comparacao.png            modelo inicial x otimizado
    tabela_estudo_parametrico.csv, tabela_comparacao.csv
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ARQ_HIST = 'etapa3_historico.csv'
SAIDA = 'figuras_etapa3'
FY_MPA = 288.0
CEN = ['C12', 'C11', 'C12_NC', 'C11_NC']
H_LIM = {'vigas': (0.40, 0.95), 'pilares': (0.33, 0.60)}

# paleta categorica validada (slots 1-3 e neutros)
AZUL, LARANJA, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
VERMELHO = '#ec4647'
plt.rcParams.update({
    'font.size': 10, 'axes.edgecolor': GRID, 'axes.labelcolor': INK2, 'xtick.color': INK2,
    'ytick.color': INK2, 'text.color': INK, 'axes.titlecolor': INK, 'axes.titlesize': 11,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8, 'axes.axisbelow': True,
    'axes.spines.top': False, 'axes.spines.right': False, 'figure.dpi': 220,
    'savefig.bbox': 'tight', 'legend.frameon': False,
})

os.makedirs(SAIDA, exist_ok=True)
H = pd.read_csv(ARQ_HIST)
H['hv'] = pd.to_numeric(H['h_vigas_m'], errors='coerce')
H['hp'] = pd.to_numeric(H['h_pilares_m'], errors='coerce')
H['viavel_b'] = H['viavel'] == 'sim'

D = H.groupby('aval').agg(
    fase=('fase', 'first'), hv=('hv', 'first'), hp=('hp', 'first'),
    massa_obj=('massa_obj_kg', 'first'), g_max=('g_max', 'first'), f_pen=('f_pen', 'first'),
    viavel=('viavel_b', 'first'), sigma_pior=('sigma_max_MPa', 'max'),
    lambda_sev_min=('lambda_severe', 'min')).reset_index()

P = D[D.fase == 'parametrico']
O = D[D.fase == 'otimizacao']
ini = D[D.fase == 'inicial'].iloc[0]
cand = D[D.fase.isin(['parametrico', 'otimizacao']) & D.viavel]
best = cand.loc[cand.massa_obj.idxmin()] if len(cand) else None

def salvar(fig, nome):
    fig.savefig(os.path.join(SAIDA, nome))
    plt.close(fig)

def cores_hp(niveis):
    return dict(zip(niveis, [AZUL, LARANJA, AQUA, INK2][:len(niveis)]))

# ---------------------------------------------------------------- fig1 / fig2
hps = sorted(P.hp.unique())
cor = cores_hp(hps)
HP = H[H.fase == 'parametrico']

fig, axs = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
for ax, c in zip(axs.ravel(), CEN):
    for hp in hps:
        d = HP[(HP.cenario == c) & (HP.hp == hp)].sort_values('hv')
        ax.plot(d.hv, d.sigma_max_MPa, '-o', color=cor[hp], lw=2, ms=5, label='h_p = %.2f m' % hp)
    ax.axhline(FY_MPA, color=VERMELHO, ls='--', lw=1.2)
    ax.set_title('Cenário %s' % c, loc='left')
axs[0, 0].text(P.hv.min() + 0.005, FY_MPA + 3, 'f_y = 288 MPa', color=VERMELHO, fontsize=9)
axs[0, 0].legend(loc='lower left', fontsize=9)
for ax in axs[1]:
    ax.set_xlabel('h_vigas (m)')
for ax in axs[:, 0]:
    ax.set_ylabel('σ máx em λ = 1 (MPa)')
fig.suptitle('Estudo paramétrico: tensão máxima', x=0.01, ha='left', fontsize=12)
salvar(fig, 'fig1_parametrico_sigma.png')

fig, ax = plt.subplots(figsize=(6.5, 4.2))
for hp in hps:
    d = P[P.hp == hp].sort_values('hv')
    ax.plot(d.hv, d.massa_obj / 1000, '-o', color=cor[hp], lw=2, ms=5, label='h_p = %.2f m' % hp)
ax.axhline(ini.massa_obj / 1000, color=INK2, ls=':', lw=1.2)
ax.text(P.hv.min(), ini.massa_obj / 1000 + 0.15, 'modelo inicial', color=INK2, fontsize=9)
ax.set_xlabel('h_vigas (m)'); ax.set_ylabel('massa, pior cenário (t)')
ax.set_title('Estudo paramétrico: massa', loc='left'); ax.legend(fontsize=9)
salvar(fig, 'fig2_parametrico_massa.png')

# ---------------------------------------------------------------- tabela parametrica
piv = H[H.fase == 'parametrico'].pivot_table(index='aval', columns='cenario', values='sigma_max_MPa')
piv.columns = ['sigma_%s_MPa' % c for c in piv.columns]
tab = P.set_index('aval')[['hv', 'hp', 'massa_obj', 'sigma_pior', 'g_max', 'viavel', 'lambda_sev_min']].join(piv)
tab.to_csv(os.path.join(SAIDA, 'tabela_estudo_parametrico.csv'), float_format='%.4f')

# ---------------------------------------------------------------- fig3 influencia
resp = [('massa_obj', 'Massa'), ('sigma_pior', 'σ máx (pior cenário)'), ('lambda_sev_min', 'λ severo (mínimo)')]
efeitos = {'h_vigas': [], 'h_pilares': []}
for col, _ in resp:
    ref = ini[col]
    for fator, nome in (('hv', 'h_vigas'), ('hp', 'h_pilares')):
        m = P.groupby(fator)[col].mean().sort_index()
        efeitos[nome].append(100 * (m.iloc[-1] - m.iloc[0]) / ref)
fig, ax = plt.subplots(figsize=(7, 4))
x = np.arange(len(resp)); w = 0.36
def _fmt_br(v):
    return ('%.2f' % v).replace('.', ',')
lbl_hv = 'h_vigas (%s → %s m)' % (_fmt_br(P.hv.min()), _fmt_br(P.hv.max()))
lbl_hp = 'h_pilares (%s → %s m)' % (_fmt_br(P.hp.min()), _fmt_br(P.hp.max()))
b1 = ax.bar(x - w / 2, efeitos['h_vigas'], w, color=AZUL, label=lbl_hv)
b2 = ax.bar(x + w / 2, efeitos['h_pilares'], w, color=LARANJA, label=lbl_hp)
for bars in (b1, b2):
    for b in bars:
        v = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, v + (1.5 if v >= 0 else -1.5), '%+.1f%%' % v,
                ha='center', va='bottom' if v >= 0 else 'top', fontsize=9)
ax.axhline(0, color=INK2, lw=1)
ax.set_xticks(x); ax.set_xticklabels([n for _, n in resp])
ax.set_ylabel('variação do menor ao maior nível\n(% do valor do modelo inicial)')
ax.set_title('Influência das variáveis (efeito principal)', loc='left'); ax.legend(fontsize=9)
ax.margins(y=0.15)
salvar(fig, 'fig3_influencia.png')

# ---------------------------------------------------------------- fig4 espaco de projeto
S = D[D.fase.isin(['parametrico', 'otimizacao']) & D.hv.notna() & np.isfinite(D.sigma_pior)].drop_duplicates(['hv', 'hp'])
if len(S) >= 6:
    def base(v, p):
        return np.column_stack([np.ones_like(v), v, p, v * v, p * p, v * p])
    cs = np.linalg.lstsq(base(S.hv.values, S.hp.values), S.sigma_pior.values, rcond=None)[0]
    cm = np.linalg.lstsq(base(S.hv.values, S.hp.values), S.massa_obj.values, rcond=None)[0]
    gv, gp = np.meshgrid(np.linspace(*H_LIM['vigas'], 120), np.linspace(*H_LIM['pilares'], 120))
    Z = (base(gv.ravel(), gp.ravel()) @ cs).reshape(gv.shape)
    Mz = (base(gv.ravel(), gp.ravel()) @ cm).reshape(gv.shape) / 1000
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    cf = ax.contourf(gv, gp, Z, levels=12, cmap='Blues_r', alpha=0.85)
    fig.colorbar(cf, ax=ax, label='σ máx ajustado (MPa)')
    ax.contour(gv, gp, Z, levels=[FY_MPA], colors=VERMELHO, linewidths=2)
    cl = ax.contour(gv, gp, Mz, levels=8, colors=INK2, linewidths=0.8, linestyles='--')
    ax.clabel(cl, fmt='%.1f t', fontsize=8)
    ax.scatter(P.hv, P.hp, s=22, facecolor='white', edgecolor=INK, zorder=3, label='estudo paramétrico')
    if len(O):
        ax.plot(O.hv, O.hp, '-', color=LARANJA, lw=1.2, zorder=4)
        ax.scatter(O.hv, O.hp, s=18, color=LARANJA, zorder=4, label='otimização (Nelder-Mead)')
    if best is not None:
        ax.scatter([best.hv], [best.hp], marker='*', s=260, color=AQUA, edgecolor=INK, zorder=5, label='melhor solução')
    ax.text(0.41, 0.585, 'linha vermelha: σ = f_y (viável à direita)', color=VERMELHO, fontsize=9)
    ax.set_xlabel('h_vigas (m)'); ax.set_ylabel('h_pilares (m)')
    ax.set_title('Espaço de projeto (superfície quadrática ajustada às simulações)', loc='left')
    ax.legend(loc='upper right', fontsize=8, framealpha=0.9, frameon=True)
    salvar(fig, 'fig4_espaco_projeto.png')

# ---------------------------------------------------------------- fig5 evolucao
if len(O):
    Oo = O.reset_index(drop=True)
    it = np.arange(1, len(Oo) + 1)
    melhor = Oo.massa_obj.where(Oo.viavel).cummin().ffill()
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7), sharex=True)
    ax = axs[0, 0]
    ax.plot(it, Oo.massa_obj / 1000, '-', color=INK2, lw=1)
    ax.scatter(it[Oo.viavel], Oo.massa_obj[Oo.viavel] / 1000, s=22, color=AZUL, label='viável', zorder=3)
    ax.scatter(it[~Oo.viavel], Oo.massa_obj[~Oo.viavel] / 1000, s=26, marker='x', color=VERMELHO, label='inviável', zorder=3)
    ax.step(it, melhor / 1000, where='post', color=AQUA, lw=2.2, label='melhor viável')
    ax.axhline(ini.massa_obj / 1000, color=INK2, ls=':', lw=1.2)
    ax.text(it[-1], ini.massa_obj / 1000, 'inicial ', color=INK2, fontsize=9, ha='right', va='bottom')
    ax.set_ylabel('massa M(x) (t)'); ax.set_title('Função objetivo', loc='left'); ax.legend(fontsize=8)
    ax = axs[0, 1]
    ax.plot(it, Oo.f_pen, '-o', color=AZUL, ms=4, lw=1.5)
    ax.set_ylabel('F(x) = M/M0 + ρ Σ max(0, g)'); ax.set_title('Função penalizada', loc='left')
    ax = axs[1, 0]
    ax.plot(it, Oo.sigma_pior, '-o', color=AZUL, ms=4, lw=1.5)
    ax.axhline(FY_MPA, color=VERMELHO, ls='--', lw=1.2)
    ax.text(it[0], FY_MPA + 1, 'f_y = 288 MPa', color=VERMELHO, fontsize=9)
    ax.set_xlabel('avaliação (otimização)'); ax.set_ylabel('σ máx, pior cenário (MPa)'); ax.set_title('Restrição', loc='left')
    ax = axs[1, 1]
    ax.plot(it, Oo.hv, '-o', color=AZUL, ms=4, lw=1.5, label='h_vigas')
    ax.plot(it, Oo.hp, '-o', color=LARANJA, ms=4, lw=1.5, label='h_pilares')
    ax.set_xlabel('avaliação (otimização)'); ax.set_ylabel('altura h (m)'); ax.set_title('Variáveis de projeto', loc='left')
    ax.legend(fontsize=8)
    salvar(fig, 'fig5_evolucao_otimizacao.png')

# ---------------------------------------------------------------- comparacao
if best is not None:
    A = H[H.aval == D[D.fase == 'inicial'].aval.iloc[0]].set_index('cenario')
    B = H[H.aval == best.aval].set_index('cenario')
    grandezas = [('massa_kg', 'Massa (kg)'), ('sigma_max_MPa', 'σ máx em λ=1 (MPa)'),
                 ('lambda_light', 'λ em θ=0,05'), ('lambda_moderate', 'λ em θ=0,12'),
                 ('lambda_severe', 'λ em θ=0,25'), ('delta_lambda1_mm', 'δ em λ=1 (mm)'),
                 ('PEEQ_max_final', 'PEEQ máx final')]
    linhas = []
    for col, nome in grandezas:
        for c in CEN:
            a, b = float(A.loc[c, col]), float(B.loc[c, col])
            linhas.append({'grandeza': nome, 'cenario': c, 'inicial': a, 'otimizado': b,
                           'variacao_abs': b - a, 'variacao_pct': 100 * (b - a) / a if a else np.nan})
    for c in CEN:
        a, b = float(A.loc[c, 'sigma_max_MPa']), float(B.loc[c, 'sigma_max_MPa'])
        linhas.append({'grandeza': 'Folga em σ (% de f_y)', 'cenario': c, 'inicial': 100 * (1 - a / FY_MPA),
                       'otimizado': 100 * (1 - b / FY_MPA), 'variacao_abs': 100 * (a - b) / FY_MPA, 'variacao_pct': np.nan})
        linhas.append({'grandeza': 'Atende σ ≤ f_y', 'cenario': c, 'inicial': A.loc[c, 'atende_sigma'],
                       'otimizado': B.loc[c, 'atende_sigma'], 'variacao_abs': np.nan, 'variacao_pct': np.nan})
    linhas.append({'grandeza': 'Massa objetivo M(x) (kg)', 'cenario': 'pior caso', 'inicial': ini.massa_obj,
                   'otimizado': best.massa_obj, 'variacao_abs': best.massa_obj - ini.massa_obj,
                   'variacao_pct': 100 * (best.massa_obj - ini.massa_obj) / ini.massa_obj})
    T = pd.DataFrame(linhas)
    T.to_csv(os.path.join(SAIDA, 'tabela_comparacao.csv'), index=False, float_format='%.4f')

    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7))
    paineis = [('massa_kg', 'Massa (kg)'), ('sigma_max_MPa', 'σ máx em λ = 1 (MPa)'),
               ('lambda_severe', 'λ em θ = 0,25 (severo)'), ('delta_lambda1_mm', 'δ em λ = 1 (mm)')]
    x = np.arange(len(CEN)); w = 0.38
    for ax, (col, nome) in zip(axs.ravel(), paineis):
        va = [float(A.loc[c, col]) for c in CEN]
        vb = [float(B.loc[c, col]) for c in CEN]
        r1 = ax.bar(x - w / 2, va, w, color=INK2, label='inicial')
        r2 = ax.bar(x + w / 2, vb, w, color=AZUL, label='otimizado (h_v=%.3f; h_p=%.3f)' % (best.hv, best.hp))
        top = max(va + vb)
        for rr in (r1, r2):
            for r in rr:
                ax.text(r.get_x() + r.get_width() / 2, r.get_height() + top * 0.01,
                        ('%.0f' % r.get_height()) if top > 100 else ('%.2f' % r.get_height()),
                        ha='center', va='bottom', fontsize=8)
        if col == 'sigma_max_MPa':
            ax.axhline(FY_MPA, color=VERMELHO, ls='--', lw=1.2)
            ax.text(-0.45, FY_MPA + 3, 'f_y', color=VERMELHO, fontsize=9)
        if col == 'massa_kg':
            ax.set_title('Massa (kg): variação ' + ' / '.join('%+.1f%%' % (100 * (b / a - 1)) for a, b in zip(va, vb)), loc='left', fontsize=9)
            continue_title = True
        ax.set_xticks(x); ax.set_xticklabels(CEN); ax.margins(y=0.12)
        if col != 'massa_kg':
            ax.set_title(nome, loc='left')
    h_, l_ = axs[0, 0].get_legend_handles_labels()
    fig.legend(h_, l_, loc='lower center', ncol=2, fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    salvar(fig, 'fig6_comparacao.png')

    print('\n=== MELHOR SOLUCAO: h_vigas = %.3f m, h_pilares = %.3f m ===' % (best.hv, best.hp))
    print('massa (pior caso): %.1f kg -> %.1f kg (%+.2f%%)' % (ini.massa_obj, best.massa_obj,
          100 * (best.massa_obj - ini.massa_obj) / ini.massa_obj))
    print('sigma_max pior cenario: %.1f -> %.1f MPa (limite %.0f)' % (ini.sigma_pior, best.sigma_pior, FY_MPA))
    print(T[T.grandeza.isin(['Massa (kg)', 'σ máx em λ=1 (MPa)', 'λ em θ=0,25'])].to_string(index=False))
else:
    print('Nenhum projeto viavel encontrado - sem comparacao.')
print('\nFiguras e tabelas em ./%s/' % SAIDA)
