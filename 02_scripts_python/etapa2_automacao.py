# -*- coding: utf-8 -*-
"""
Parametriza o modelo-base 'modelo_base_v3.cae'
Saída: 'resultados_etapa2.csv'
Organização:
  BLOCO 1 - Dados de entrada fixos (cenários de colapso, seções iniciais, material, limites de tensão e de altura)
  BLOCO 2 - Variáveis de projeto: altura h da seção das vigas dos vãos danificados e dos pilares adjacentes (lidas de parametros.csv)
  BLOCO 3 - Saídas avaliadas: massa total e tensão normal máxima no nível de carga de projeto, para cada posição de colapso.
"""
from abaqus import *
from abaqusConstants import *
from odbAccess import openOdb
import csv, time, sys, os

def abrir_csv(caminho, modo):
    if sys.version_info[0] < 3:
        return open(caminho, modo + 'b')
    return open(caminho, modo, newline='')

# BLOCO 1 - DADOS DE ENTRADA FIXOS
try:
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))
except NameError:
    BASE_DIR = os.getcwd()

_CANDIDATOS_CAE = [
    os.path.join(BASE_DIR, 'modelo_base_v3.cae'),
    os.path.join(BASE_DIR, '..', '02_modelo_base', 'modelo_base_v3.cae'),
]
CAE_BASE   = next((p for p in _CANDIDATOS_CAE if os.path.exists(p)), _CANDIDATOS_CAE[0])
CAE_SAIDA  = os.path.join(BASE_DIR, 'modelo_parametrizado.cae')
ARQ_PARAMS = os.path.join(BASE_DIR, 'parametros.csv')
ARQ_SAIDA  = os.path.join(BASE_DIR, 'resultados_etapa2.csv')
DIR_JOBS   = os.path.join(BASE_DIR, 'jobs_etapa2')

def job_concluido(nome_job):
    sta = os.path.join(DIR_JOBS, nome_job + '.sta')
    if not os.path.exists(sta):
        return False
    with open(sta, 'r') as f:
        return 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in f.read()

POSICOES_COLAPSO = ['C12', 'C11', 'C12_NC', 'C11_NC']
CENARIOS = {
    'C12':    ('Portico_C12_WC', 'BEAMS_DAMAGED_BAYS',     'COLS_ADJACENT'), 'C11':    ('Portico_C11_WC', 'BEAMS_DAMAGED_BAYS_C11', 'COLS_ADJACENT_C11'),
    'C12_NC': ('Portico_C12_NC', 'BEAMS_DAMAGED_BAYS',     'COLS_ADJACENT'), 'C11_NC': ('Portico_C11_NC', 'BEAMS_DAMAGED_BAYS_C11', 'COLS_ADJACENT_C11'),
}
NO_6 = (0.0, 4.57)                
NO_41 = (0.0, 30.19)              

# Seções iniciais: perfis W AISC atribuídos no modelo-base
E_ACO, NU_ACO, RHO = 200.0e9, 0.30, 7850.0     
FY = 288.0e6                                    

# Limites
SIGMA_ADM = FY                    # tensão normal admissível 
H_LIM = {'vigas': (0.40, 0.95), 'pilares': (0.33, 0.60)}
LAMBDA_PROJ = 1.0                 # nível de carga de projeto
VAO = 9.14                        
THETAS = (0.05, 0.12, 0.25)       # Light, Moderate, Severe
REUSAR_ODB = True                 

# BLOCO 2 - VARIÁVEIS DE PROJETO: altura h das seções
def secao_com_altura(model, sec_original, h):
    nome = '%s_h%03d' % (sec_original, int(round(h * 1000)))
    if nome in model.sections:
        return nome
    pr = model.profiles[model.sections[sec_original].profile]
    model.IProfile(name='P' + nome, l=h / 2.0, h=h, b1=pr.b1, b2=pr.b2, t1=pr.t1, t2=pr.t2, t3=pr.t3)
    model.BeamSection(name=nome, integration=DURING_ANALYSIS, profile='P' + nome, material=model.sections[sec_original].material, poissonRatio=NU_ACO)
    return nome

def indices_do_set(p, nome):
    return set(e.index for e in p.sets[nome].edges)

def regiao_da_atribuicao(p, sa):
    nome = sa.region[0]
    st = p.sets[nome] if nome in p.sets else p.allInternalSets[nome]
    return set(e.index for e in st.edges)

def arestas(p, indices):
    indices = sorted(indices)
    seq = p.edges[indices[0]:indices[0] + 1]
    for i in indices[1:]:
        seq += p.edges[i:i + 1]
    return seq

def aplicar_altura(model, nome_set, h, tag):
    if h is None:
        return
    p = model.parts['Portico_8x4']
    alvo = indices_do_set(p, nome_set)
    antigas = [(regiao_da_atribuicao(p, sa), sa.sectionName) for sa in p.sectionAssignments]
    for i in range(len(p.sectionAssignments) - 1, -1, -1):
        del p.sectionAssignments[i]
    for k, (idx, sec) in enumerate(antigas):
        fora, dentro = idx - alvo, idx & alvo
        if fora:
            st = p.Set(name='SA_%s_%d_fora' % (tag, k), edges=arestas(p, fora))
            p.SectionAssignment(region=st, sectionName=sec)
        if dentro:
            st = p.Set(name='SA_%s_%d_h' % (tag, k), edges=arestas(p, dentro))
            p.SectionAssignment(region=st, sectionName=secao_com_altura(model, sec, h))

def ler_h(valor, grupo):
    if valor.strip().upper() == 'ORIGINAL':
        return None
    h = float(valor)
    hmin, hmax = H_LIM[grupo]
    if not (hmin <= h <= hmax):
        raise ValueError('h_%s = %.3f fora de [%.3f, %.3f]' % (grupo, h, hmin, hmax))
    return h

# BLOCO 3 - SAÍDAS: massa (objetivo) e tensão normal máxima (restrição)
def massa_total(model):
    m = 0.0
    p = model.parts['Portico_8x4']
    for sa in p.sectionAssignments:
        pr = model.profiles[model.sections[sa.sectionName].profile]
        A = pr.b1 * pr.t1 + pr.b2 * pr.t2 + (pr.h - pr.t1 - pr.t2) * pr.t3
        for i in regiao_da_atribuicao(p, sa):
            m += RHO * A * p.edges[i].getSize(printResults=False)
    return m

def interp(xs, ys, alvo):
    for i in range(1, len(xs)):
        if (xs[i - 1] - alvo) * (xs[i] - alvo) <= 0 and xs[i] != xs[i - 1]:
            t = (alvo - xs[i - 1]) / (xs[i] - xs[i - 1])
            return ys[i - 1] + t * (ys[i] - ys[i - 1])
    return float('nan')

def extrair(odb_path, xy_monitor):
    odb = openOdb(odb_path, readOnly=True)
    step = odb.steps[list(odb.steps.keys())[-1]]

    lpf, u2 = None, None
    for nome_reg, hr in step.historyRegions.items():
        ho = hr.historyOutputs
        chaves = list(ho.keys())          
        if 'LPF' in chaves:
            lpf = ho['LPF'].data
        if 'U2' in chaves and nome_reg.startswith('Node'):
            u2 = ho['U2'].data
    t_l = [d[0] for d in lpf]; lam = [d[1] for d in lpf]
    t_u = [d[0] for d in u2]; v_u = [d[1] for d in u2]
    theta = [abs(interp(t_u, v_u, t)) / VAO for t in t_l]

    quadro = step.frames[-1]
    for fr in step.frames:
        if interp(t_l, lam, fr.frameValue) >= LAMBDA_PROJ:
            quadro = fr
            break
    sigma = max(abs(v.data[0]) for v in quadro.fieldOutputs['S'].values)
    lam_quadro = interp(t_l, lam, quadro.frameValue)

    # U1 dos nós 6 e 41 em theta = 0,25 rad, quadro a quadro pelo campo U
    inst = list(odb.rootAssembly.instances.values())[0]
    def rotulo(xy):
        return min(inst.nodes, key=lambda n: (n.coordinates[0] - xy[0]) ** 2 + (n.coordinates[1] - xy[1]) ** 2).label
    lab6, lab41, labm = rotulo(NO_6), rotulo(NO_41), rotulo(xy_monitor)
    th_fr, u1_6, u1_41 = [], [], []
    for fr in step.frames:
        u = dict((v.nodeLabel, v.data) for v in fr.fieldOutputs['U'].values
                 if v.instance is not None and v.instance.name == inst.name)
        th_fr.append(abs(u[labm][1]) / VAO)
        u1_6.append(u[lab6][0]); u1_41.append(u[lab41][0])

    ult = step.frames[-1]
    peeq = float('nan')
    if 'PEEQ' in list(ult.fieldOutputs.keys()):
        peeq = max(v.data for v in ult.fieldOutputs['PEEQ'].values)

    res = {
        'sigma_max_MPa': sigma / 1e6, 'lambda_quadro_sigma': lam_quadro, 'delta_lambda1_mm': 1000 * VAO * interp(lam, theta, 1.0),
        'lambda_light': interp(theta, lam, THETAS[0]), 'lambda_moderate': interp(theta, lam, THETAS[1]), 'lambda_severe': interp(theta, lam, THETAS[2]),
        'U1_N6_severe_m': interp(th_fr, u1_6, THETAS[2]), 'U1_N41_severe_m': interp(th_fr, u1_41, THETAS[2]), 'PEEQ_max_final': peeq,
    }
    odb.close()
    return res

# EXECUÇÃO: cada projeto do parametros.csv em todas as posições de colapso
if not os.path.exists(DIR_JOBS):
    os.makedirs(DIR_JOBS)
cwd_orig = os.getcwd()
os.chdir(DIR_JOBS)

openMdb(pathName=CAE_BASE)
with open(ARQ_PARAMS) as f:
    projetos = list(csv.DictReader(f))

campos = ['id', 'cenario', 'h_vigas_m', 'h_pilares_m', 'status', 'cpu_s', 'massa_kg',
          'sigma_max_MPa', 'atende_sigma', 'lambda_quadro_sigma', 'delta_lambda1_mm',
          'lambda_light', 'lambda_moderate', 'lambda_severe',
          'U1_N6_severe_m', 'U1_N41_severe_m', 'PEEQ_max_final']

with abrir_csv(ARQ_SAIDA, 'w') as f:
    csv.DictWriter(f, fieldnames=campos).writeheader()

for pj in projetos:
    for cen in POSICOES_COLAPSO:
        base, set_vigas, set_pil = CENARIOS[cen]
        nome = 'R%s_%s' % (pj['id'], cen)
        odb_arq = os.path.join(DIR_JOBS, nome + '.odb')
        linha = {'id': pj['id'], 'cenario': cen,
                 'h_vigas_m': pj['h_vigas_m'], 'h_pilares_m': pj['h_pilares_m']}
        try:
            hv = ler_h(pj['h_vigas_m'], 'vigas')
            hp = ler_h(pj['h_pilares_m'], 'pilares')
            if nome in mdb.models:
                del mdb.models[nome]
            m = mdb.Model(name=nome, objectToCopy=mdb.models[base])
            aplicar_altura(m, set_vigas, hv, 'V')
            aplicar_altura(m, set_pil, hp, 'P')
            linha['massa_kg'] = round(massa_total(m), 1)

            if REUSAR_ODB and os.path.exists(odb_arq) and job_concluido(nome):
                concluido = True
                status_job = COMPLETED
            else:
                if nome in mdb.jobs:
                    del mdb.jobs[nome]
                j = mdb.Job(name=nome, model=nome, numCpus=1)
                t0 = time.time()
                j.submit(consistencyChecking=OFF)
                j.waitForCompletion()
                linha['cpu_s'] = round(time.time() - t0, 1)
                status_job = j.status
                concluido = job_concluido(nome) or (status_job == COMPLETED)

            if not concluido:
                linha['status'] = 'falhou (%s) - ver %s.msg' % (status_job, nome)
            else:
                linha.update(extrair(odb_arq, (0.0, 4.57) if cen.startswith('C11') else (9.14, 4.57)))
                linha['atende_sigma'] = 'sim' if linha['sigma_max_MPa'] * 1e6 <= SIGMA_ADM else 'nao'
                linha['status'] = 'ok'
        except Exception as e:
            linha['status'] = 'erro: %s' % e
        with abrir_csv(ARQ_SAIDA, 'a') as f:
            csv.DictWriter(f, fieldnames=campos, extrasaction='ignore').writerow(linha)

mdb.saveAs(pathName=CAE_SAIDA)
os.chdir(cwd_orig)