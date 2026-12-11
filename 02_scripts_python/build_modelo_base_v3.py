# -*- coding: utf-8 -*-
"""
MAC-034 - Metodos Computacionais Aplicados (UFJF)
Tema 03: Colapso progressivo em porticos
Etapa 1 - Modelar (v3 - versao final de entrega): Construcao do modelo-base 2D
no Abaqus (modelo_base_v3.cae) com 5 modelos padronizados utilizando o mesmo
material elastoplastico bilinear (Steel_A992_Naghavi).

Estrutura de referencia:
    Naghavi & Tavakoli (2021), AUT Journal of Civil Engineering, 5(2), 311-324.
    Portico metalico plano SMRF de 8 pavimentos e 4 vaos (45 nos estruturais,
    72 barras no estado intacto, 18 perfis W padrao AISC).

Cenarios contemplados em modelo_base_v3.cae (5 modelos):
    1. Portico_Intact  (intacto, 72 barras, 5 apoios ENCASTRE, elastoplastico,
                        Static General, NLGEOM=ON, GSA nominal Omega=1.00, B21 n=8)
    2. Portico_C12_NC  (remove C12 / Barra 2, elastoplastico, Riks, NLGEOM=OFF,
                        Vaos 1-2 com Omega_N=1.33, B21 n=8, 541 nos de usuario)
    3. Portico_C12_WC  (remove C12 / Barra 2, elastoplastico, Riks, NLGEOM=ON,
                        Vaos 1-2 com Omega_N=1.33, B21 n=8, 541 nos de usuario)
    4. Portico_C11_NC  (remove C11 / Barra 1, elastoplastico, Riks, NLGEOM=OFF,
                        Vao 1 com Omega_N=1.33, B21 n=8, 541 nos de usuario)
    5. Portico_C11_WC  (remove C11 / Barra 1, elastoplastico, Riks, NLGEOM=ON,
                        Vao 1 com Omega_N=1.33, B21 n=8, 541 nos de usuario)

Unidades SI consistentes:
    Comprimento: m | Forca: N | Tensao/Modulo: Pa (N/m^2) | Massa: kg | Densidade: kg/m^3

Uso via CLI (a partir de runs/etapa1 para isolar arquivos temporarios do Abaqus):
    C:\\SIMULIA\\Commands\\abaqus.bat cae noGUI=..\\..\\02_modelo_base\\build_modelo_base_v3.py
"""

import csv
import inspect
import os

from abaqus import *
from abaqusConstants import *
import assembly
import load
import material
import mesh
import part
import section
import sketch
import step


# ==============================================================================
# 1. CAMINHOS E CONSTANTES DO MODELO-BASE
# ==============================================================================

try:
    THIS_DIR = os.path.dirname(os.path.abspath(__file__))
except NameError:
    try:
        THIS_DIR = os.path.dirname(os.path.abspath(inspect.getfile(inspect.currentframe())))
    except Exception:
        THIS_DIR = os.path.abspath(os.path.join(os.getcwd(), "..", "..", "02_modelo_base"))

PROJECT_DIR = os.path.dirname(THIS_DIR)
CAE_OUTPUT_PATH = os.path.join(THIS_DIR, "modelo_base_v3.cae")
AISC_CSV_PATH = (
    r"C:\Users\renan\Documents\UFJF\Mecanica das Estruturas\A2\referencias"
    r"\perfis_aisc_naghavi2021.csv"
)

# Malha padrao recomendada apos estudo de convergencia da Etapa 1 (n=8 elem B21/barra)
DEFAULT_N_ELEM = 8

# Geometria do portico 8x4 (m)
L_BAY = 9.14
B_TRIB = 4.57
X_COORDS = (0.0, 9.14, 18.28, 27.42, 36.56)
Y_COORDS = (0.0, 4.57, 8.23, 11.89, 15.55, 19.21, 22.87, 26.53, 30.19)

# Propriedades do aco estrutural nominal (Naghavi & Tavakoli, 2021 - Tabela 3)
E_STEEL = 200.0e9       # Pa (200 GPa)
NU_STEEL = 0.30         # Coeficiente de Poisson
FY_STEEL = 288.0e6      # Pa (288 MPa)
ET_RATIO = 0.02         # Razao de endurecimento pos-escoamento Et / E = 2%
ET_STEEL = ET_RATIO * E_STEEL
# Modulo plastico equivalente H = d_sigma / d_eps_p para modelo elastoplastico bilinear
# 1/Et = 1/E + 1/H  =>  H = (E * Et) / (E - Et)
H_PLASTIC = (E_STEEL * ET_STEEL) / (E_STEEL - ET_STEEL)
RHO_STEEL = 7850.0      # kg/m^3

# Carregamentos gravitacionais distribuidos (GSA 2016: 1.2 DL + 0.5 LL)
Q_FLOOR_BASE = 1.2 * 5.00e3 + 0.5 * 2.40e3   # 7200.0 N/m^2
Q_ROOF_BASE = 1.2 * 3.00e3 + 0.5 * 0.96e3    # 4080.0 N/m^2
W_FLOOR_BASE = Q_FLOOR_BASE * B_TRIB         # 32904.0 N/m
W_ROOF_BASE = Q_ROOF_BASE * B_TRIB           # 18645.6 N/m
OMEGA_N_DAMAGED = 1.33                       # Amplificacao dinamica GSA (vaos diretamente acima)

# Atribuicao de perfis por pavimento (Tabela 1 do artigo): (viga, pilar_ext, pilar_int)
FLOOR_SECTIONS = {
    1: ("W30x124", "W14x283", "W14x342"),
    2: ("W30x116", "W14x159", "W14x257"),
    3: ("W30x116", "W14x145", "W14x257"),
    4: ("W30x108", "W14x132", "W14x233"),
    5: ("W27x102", "W14x109", "W14x211"),
    6: ("W21x93",  "W14x109", "W14x176"),
    7: ("W21x83",  "W14x99",  "W14x132"),
    8: ("W18x60",  "W14x99",  "W14x132"),
}

# Fallback dos 18 perfis AISC em SI (m), caso o CSV externo nao esteja acessivel
FALLBACK_PROFILES_SI = {
    "W18x60":  {"d": 0.46228, "bf": 0.19202, "tf": 0.01765, "tw": 0.01054},
    "W21x83":  {"d": 0.54356, "bf": 0.21222, "tf": 0.02121, "tw": 0.01308},
    "W21x93":  {"d": 0.54864, "bf": 0.21387, "tf": 0.02362, "tw": 0.01473},
    "W27x102": {"d": 0.68834, "bf": 0.25438, "tf": 0.02108, "tw": 0.01308},
    "W30x108": {"d": 0.75692, "bf": 0.26606, "tf": 0.01930, "tw": 0.01384},
    "W30x116": {"d": 0.76200, "bf": 0.26657, "tf": 0.02159, "tw": 0.01435},
    "W30x124": {"d": 0.76708, "bf": 0.26708, "tf": 0.02362, "tw": 0.01486},
    "W14x99":  {"d": 0.36068, "bf": 0.36995, "tf": 0.01981, "tw": 0.01232},
    "W14x109": {"d": 0.36322, "bf": 0.37097, "tf": 0.02184, "tw": 0.01333},
    "W14x132": {"d": 0.37338, "bf": 0.37401, "tf": 0.02616, "tw": 0.01638},
    "W14x145": {"d": 0.37592, "bf": 0.39370, "tf": 0.02769, "tw": 0.01727},
    "W14x159": {"d": 0.38100, "bf": 0.39535, "tf": 0.03023, "tw": 0.01892},
    "W14x176": {"d": 0.38608, "bf": 0.39751, "tf": 0.03327, "tw": 0.02108},
    "W14x211": {"d": 0.39878, "bf": 0.40132, "tf": 0.03962, "tw": 0.02489},
    "W14x233": {"d": 0.40640, "bf": 0.40361, "tf": 0.04369, "tw": 0.02718},
    "W14x257": {"d": 0.41656, "bf": 0.40627, "tf": 0.04801, "tw": 0.02984},
    "W14x283": {"d": 0.42418, "bf": 0.40919, "tf": 0.05258, "tw": 0.03277},
    "W14x342": {"d": 0.44450, "bf": 0.41554, "tf": 0.06274, "tw": 0.03912},
}


def load_aisc_profiles(csv_path=AISC_CSV_PATH):
    """Carrega dimensoes (d, bf, tf, tw) em metros do catalogo AISC."""
    if os.path.isfile(csv_path):
        profiles = {}
        with open(csv_path, "r") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                profiles[row["perfil"].strip()] = {
                    "d": float(row["d_mm"]) / 1000.0,
                    "bf": float(row["bf_mm"]) / 1000.0,
                    "tf": float(row["tf_mm"]) / 1000.0,
                    "tw": float(row["tw_mm"]) / 1000.0,
                    "A_aisc": float(row["A_m2"]),
                    "Ix_aisc": float(row["Ix_m4"]),
                    "Zx_aisc": float(row["Zx_m3"]),
                }
        return profiles
    return dict(FALLBACK_PROFILES_SI)


def _find_edges_by_midpoints(edges_repo, midpoints):
    """Seleciona Sequence de arestas do Abaqus a partir de uma lista de pontos medios."""
    pts = tuple(((m[0], m[1], 0.0), ) for m in midpoints)
    return edges_repo.findAt(*pts)


def _find_vertices_by_coords(verts_repo, coords):
    """Seleciona Sequence de vertices do Abaqus a partir de coordenadas (x, y)."""
    pts = tuple(((c[0], c[1], 0.0), ) for c in coords)
    return verts_repo.findAt(*pts)


def build_frame_model(
    model_name="Portico_C12_WC",
    removed_column="C12",
    nlgeom=True,
    elastoplastic=True,
    analysis_type="RIKS",
    n_elem=DEFAULT_N_ELEM,
    n_elem_damaged=None,
    omega_damaged=OMEGA_N_DAMAGED,
    max_disp=-2.35,
    max_lpf=10.0,
    max_num_inc=500,
    initial_arc_inc=0.08,
    max_arc_inc=0.15,
    elem_code="B21",
    profiles_dict=None,
):
    """
    Constroi um modelo completo do portico 8x4 no Abaqus/CAE (mdb.models[model_name]).

    Parametros principais:
        removed_column: None (intacto), 'C12' (Barra 2, eixo 2, piso 1) ou
                        'C11' (Barra 1, eixo 1, piso 1).
        nlgeom        : True ativa nao linearidade geometrica (efeito catenaria WC).
        elastoplastic : True usa aco elastoplastico bilinear (Steel_A992_Naghavi).
        analysis_type : 'RIKS' para pushdown estatico Riks; 'STATIC' para estatico geral.
        n_elem        : Numero de elementos por barra (ou nas barras afastadas se
                        n_elem_damaged for informado).
    """
    if profiles_dict is None:
        profiles_dict = load_aisc_profiles()

    rem_col = None if removed_column is None else str(removed_column).upper()
    if rem_col not in (None, "C11", "C12"):
        raise ValueError("removed_column invalido: %r (use None, 'C11' ou 'C12')" % (removed_column,))

    if model_name in mdb.models:
        del mdb.models[model_name]
    mod = mdb.Model(name=model_name, modelType=STANDARD_EXPLICIT)

    # ------------------------------------------------------------------
    # 1. DEFINICAO TOPOLOGICA DAS BARRAS (Naghavi & Tavakoli, 2021)
    # ------------------------------------------------------------------
    columns = []  # (bar_id, label, floor, axis, x, y1, y2, profile)
    beams = []    # (bar_id, label, floor, bay, x1, x2, y, profile)

    bar_id = 1
    for f in range(1, 9):
        _, ext_sec, int_sec = FLOOR_SECTIONS[f]
        y1 = Y_COORDS[f - 1]
        y2 = Y_COORDS[f]
        for ax in range(1, 6):
            label = "C%d%d" % (f, ax)
            if rem_col == "C12" and (f == 1 and ax == 2):
                bar_id += 1
                continue
            if rem_col == "C11" and (f == 1 and ax == 1):
                bar_id += 1
                continue
            sec_name = ext_sec if ax in (1, 5) else int_sec
            columns.append((bar_id, label, f, ax, X_COORDS[ax - 1], y1, y2, sec_name))
            bar_id += 1

    for f in range(1, 9):
        b_sec, _, _ = FLOOR_SECTIONS[f]
        y = Y_COORDS[f]
        for bay in range(1, 5):
            label = "B%d0%d" % (f, bay)
            x1 = X_COORDS[bay - 1]
            x2 = X_COORDS[bay]
            beams.append((bar_id, label, f, bay, x1, x2, y, b_sec))
            bar_id += 1

    # ------------------------------------------------------------------
    # 2. GEOMETRIA 2D PLANAR WIRE
    # ------------------------------------------------------------------
    sk = mod.ConstrainedSketch(name="FrameSketch", sheetSize=80.0)
    for _, _, _, _, x, y1, y2, _ in columns:
        sk.Line(point1=(x, y1), point2=(x, y2))
    for _, _, _, _, x1, x2, y, _ in beams:
        sk.Line(point1=(x1, y), point2=(x2, y))

    part_frame = mod.Part(
        name="Portico_8x4",
        dimensionality=TWO_D_PLANAR,
        type=DEFORMABLE_BODY,
    )
    part_frame.BaseWire(sketch=sk)
    del mod.sketches["FrameSketch"]

    # ------------------------------------------------------------------
    # 3. CONJUNTOS NOMINAIS E GRUPOS PARA PARAMETRIZACAO (ETAPAS 2-3)
    # ------------------------------------------------------------------
    col_mids = [(x, 0.5 * (y1 + y2)) for _, _, _, _, x, y1, y2, _ in columns]
    beam_mids = [(0.5 * (x1 + x2), y) for _, _, _, _, x1, x2, y, _ in beams]
    all_mids = col_mids + beam_mids

    part_frame.Set(name="ALL_FRAME", edges=_find_edges_by_midpoints(part_frame.edges, all_mids))
    part_frame.Set(name="ALL_COLS", edges=_find_edges_by_midpoints(part_frame.edges, col_mids))
    part_frame.Set(name="ALL_BEAMS", edges=_find_edges_by_midpoints(part_frame.edges, beam_mids))

    # Sets fisicos globais (preservados em todos os modelos)
    beams_damaged_bays_mids = [
        (0.5 * (x1 + x2), y) for _, _, _, bay, x1, x2, y, _ in beams if bay in (1, 2)
    ]
    beams_undamaged_bays_mids = [
        (0.5 * (x1 + x2), y) for _, _, _, bay, x1, x2, y, _ in beams if bay in (3, 4)
    ]
    cols_adjacent_mids = [
        (x, 0.5 * (y1 + y2)) for _, _, _, ax, x, y1, y2, _ in columns if ax in (1, 3)
    ]
    cols_axis2_above_mids = [
        (x, 0.5 * (y1 + y2)) for _, _, f, ax, x, y1, y2, _ in columns if ax == 2 and f >= 2
    ]
    cols_far_mids = [
        (x, 0.5 * (y1 + y2)) for _, _, _, ax, x, y1, y2, _ in columns if ax in (4, 5)
    ]

    part_frame.Set(
        name="BEAMS_DAMAGED_BAYS",
        edges=_find_edges_by_midpoints(part_frame.edges, beams_damaged_bays_mids),
    )
    part_frame.Set(
        name="BEAMS_UNDAMAGED_BAYS",
        edges=_find_edges_by_midpoints(part_frame.edges, beams_undamaged_bays_mids),
    )
    part_frame.Set(
        name="COLS_ADJACENT",
        edges=_find_edges_by_midpoints(part_frame.edges, cols_adjacent_mids),
    )
    part_frame.Set(
        name="COLS_AXIS2_ABOVE",
        edges=_find_edges_by_midpoints(part_frame.edges, cols_axis2_above_mids),
    )
    part_frame.Set(
        name="COLS_FAR",
        edges=_find_edges_by_midpoints(part_frame.edges, cols_far_mids),
    )

    # Sets parametricos especificos do cenario C11 (Vao 1 em todos os 8 pavimentos; Eixo 2 em todos os 8 pavimentos)
    if rem_col == "C11":
        beams_dmg_c11_mids = [
            (0.5 * (x1 + x2), y) for _, _, _, bay, x1, x2, y, _ in beams if bay == 1
        ]
        cols_adj_c11_mids = [
            (x, 0.5 * (y1 + y2)) for _, _, _, ax, x, y1, y2, _ in columns if ax == 2
        ]
        part_frame.Set(
            name="BEAMS_DAMAGED_BAYS_C11",
            edges=_find_edges_by_midpoints(part_frame.edges, beams_dmg_c11_mids),
        )
        part_frame.Set(
            name="COLS_ADJACENT_C11",
            edges=_find_edges_by_midpoints(part_frame.edges, cols_adj_c11_mids),
        )

    # Conjuntos individuais das barras-chave para pos-processamento direto
    key_col_labels = {"C11", "C12", "C13", "C14", "C15", "C21", "C22", "C23"}
    for _, label, _, _, x, y1, y2, _ in columns:
        if label in key_col_labels:
            part_frame.Set(
                name="COL_%s" % label,
                edges=_find_edges_by_midpoints(part_frame.edges, [(x, 0.5 * (y1 + y2))]),
            )

    key_beam_labels = {"B101", "B102", "B103", "B104", "B801", "B802"}
    for _, label, _, _, x1, x2, y, _ in beams:
        if label in key_beam_labels:
            part_frame.Set(
                name="BEAM_%s" % label,
                edges=_find_edges_by_midpoints(part_frame.edges, [(0.5 * (x1 + x2), y)]),
            )

    # Nos de apoio, monitoramento e cobertura (preparados para diagonais hat-truss)
    if rem_col == "C12":
        base_axes = (0, 2, 3, 4)
    elif rem_col == "C11":
        base_axes = (1, 2, 3, 4)
    else:
        base_axes = (0, 1, 2, 3, 4)

    base_coords = [(X_COORDS[i], Y_COORDS[0]) for i in base_axes]
    part_frame.Set(
        name="BASE_SUPPORTS",
        vertices=_find_vertices_by_coords(part_frame.vertices, base_coords),
    )
    for i in base_axes:
        part_frame.Set(
            name="BASE_NODE_%d" % (i + 1),
            vertices=_find_vertices_by_coords(part_frame.vertices, [(X_COORDS[i], Y_COORDS[0])]),
        )

    # No 7 = topo de C12 (9.14, 4.57); No 6 = topo de C11 (0.0, 4.57)
    part_frame.Set(
        name="NODE_7_MONITOR",
        vertices=_find_vertices_by_coords(part_frame.vertices, [(X_COORDS[1], Y_COORDS[1])]),
    )
    if rem_col == "C11":
        part_frame.Set(
            name="NODE_TOP_C11",
            vertices=_find_vertices_by_coords(part_frame.vertices, [(X_COORDS[0], Y_COORDS[1])]),
        )

    hat_truss_coords = [(x, Y_COORDS[7]) for x in X_COORDS] + [(x, Y_COORDS[8]) for x in X_COORDS]
    part_frame.Set(
        name="HAT_TRUSS_NODES",
        vertices=_find_vertices_by_coords(part_frame.vertices, hat_truss_coords),
    )

    # Conjuntos de vigas por pavimento e grupo de vao (para aplicar LineLoad com precisao)
    # Em C11: apenas Vao 1 recebe Omega_N = 1.33; Vaos 2, 3 e 4 recebem 1.00.
    # Em C12: Vaos 1 e 2 recebem Omega_N = 1.33; Vaos 3 e 4 recebem 1.00.
    # Em Intact: todos os 4 vaos recebem Omega = 1.00.
    dmg_bays = (1,) if rem_col == "C11" else (1, 2)
    und_bays = (2, 3, 4) if rem_col == "C11" else (3, 4)

    for f in range(1, 9):
        dmg_mids = [(0.5 * (x1 + x2), y) for _, _, fl, bay, x1, x2, y, _ in beams if fl == f and bay in dmg_bays]
        und_mids = [(0.5 * (x1 + x2), y) for _, _, fl, bay, x1, x2, y, _ in beams if fl == f and bay in und_bays]
        part_frame.Set(
            name="LOAD_F%d_DAMAGED_BAYS" % f,
            edges=_find_edges_by_midpoints(part_frame.edges, dmg_mids),
        )
        part_frame.Set(
            name="LOAD_F%d_UNDAMAGED_BAYS" % f,
            edges=_find_edges_by_midpoints(part_frame.edges, und_mids),
        )

    # ------------------------------------------------------------------
    # 4. MATERIAL E 18 PERFIS IProfile / SECOES DE VIGA
    # ------------------------------------------------------------------
    mat_name = "Steel_A992_Naghavi" if elastoplastic else "Steel_Elastic_Naghavi"
    mat = mod.Material(name=mat_name)
    mat.Density(table=((RHO_STEEL, ), ))
    mat.Elastic(table=((E_STEEL, NU_STEEL), ))
    if elastoplastic:
        mat.Plastic(
            table=(
                (FY_STEEL, 0.0),
                (FY_STEEL + H_PLASTIC * 0.50, 0.50),
                (FY_STEEL + H_PLASTIC * 1.00, 1.00),
            )
        )

    # Agrupamento de arestas por perfil AISC
    mids_by_profile = {}
    for _, _, _, _, x, y1, y2, prof in columns:
        mids_by_profile.setdefault(prof, []).append((x, 0.5 * (y1 + y2)))
    for _, _, _, _, x1, x2, y, prof in beams:
        mids_by_profile.setdefault(prof, []).append((0.5 * (x1 + x2), y))

    for prof_name in sorted(profiles_dict.keys()):
        dims = profiles_dict[prof_name]
        d = dims["d"]
        bf = dims["bf"]
        tf = dims["tf"]
        tw = dims["tw"]
        prof_obj_name = "PROF_%s" % prof_name
        sec_obj_name = "SEC_%s" % prof_name

        mod.IProfile(
            name=prof_obj_name,
            l=0.5 * d,
            h=d,
            b1=bf,
            b2=bf,
            t1=tf,
            t2=tf,
            t3=tw,
        )
        mod.BeamSection(
            name=sec_obj_name,
            integration=DURING_ANALYSIS,
            poissonRatio=NU_STEEL,
            profile=prof_obj_name,
            material=mat_name,
            temperatureVar=LINEAR,
            consistentMassMatrix=False,
        )

        if prof_name in mids_by_profile:
            set_name = "GRP_%s" % prof_name
            reg = part_frame.Set(
                name=set_name,
                edges=_find_edges_by_midpoints(part_frame.edges, mids_by_profile[prof_name]),
            )
            part_frame.SectionAssignment(region=reg, sectionName=sec_obj_name)

    # Orientacao CRITICA em 2D (B21/B23): n1 = (0, 0, -1) -> flexao no plano XY em torno de Ix
    part_frame.assignBeamSectionOrientation(
        region=part_frame.sets["ALL_FRAME"],
        method=N1_COSINES,
        n1=(0.0, 0.0, -1.0),
    )

    # ------------------------------------------------------------------
    # 5. MALHA (B21 - Viga 2D linear de Timoshenko; ou B23 Euler-Bernoulli)
    # ------------------------------------------------------------------
    abq_elem_code = B23 if str(elem_code).upper() == "B23" else B21
    elem_type = mesh.ElemType(elemCode=abq_elem_code, elemLibrary=STANDARD)
    part_frame.setElementType(regions=(part_frame.edges[:], ), elemTypes=(elem_type, ))

    if n_elem_damaged is None:
        part_frame.seedEdgeByNumber(
            edges=part_frame.edges[:],
            number=int(n_elem),
            constraint=FIXED,
        )
    else:
        crit_mids = beams_damaged_bays_mids + cols_adjacent_mids + cols_axis2_above_mids
        far_mids = beams_undamaged_bays_mids + cols_far_mids
        part_frame.seedEdgeByNumber(
            edges=_find_edges_by_midpoints(part_frame.edges, crit_mids),
            number=int(n_elem_damaged),
            constraint=FIXED,
        )
        part_frame.seedEdgeByNumber(
            edges=_find_edges_by_midpoints(part_frame.edges, far_mids),
            number=int(n_elem),
            constraint=FIXED,
        )
    part_frame.generateMesh()

    # ------------------------------------------------------------------
    # 6. MONTAGEM (ASSEMBLY)
    # ------------------------------------------------------------------
    asm = mod.rootAssembly
    asm.DatumCsysByDefault(CARTESIAN)
    inst = asm.Instance(name="Portico-1", part=part_frame, dependent=ON)

    # ------------------------------------------------------------------
    # 7. STEP DE ANALISE E REQUESTS DE SAIDA
    # ------------------------------------------------------------------
    nlgeom_flag = ON if nlgeom else OFF
    monitor_set_name = "NODE_TOP_C11" if rem_col == "C11" else "NODE_7_MONITOR"
    hist_name = "H-Node6" if rem_col == "C11" else "H-Node7"

    if analysis_type.upper() == "RIKS":
        step_name = "Pushdown_Riks"
        mod.StaticRiksStep(
            name=step_name,
            previous="Initial",
            description="Pushdown estatico Riks %s (%s)" % (
                rem_col or "Intact",
                "WC / NLGEOM=ON" if nlgeom else "NC / NLGEOM=OFF",
            ),
            nlgeom=nlgeom_flag,
            maxNumInc=max_num_inc,
            initialArcInc=initial_arc_inc,
            minArcInc=1.0e-5,
            maxArcInc=max_arc_inc,
            maxLPF=max_lpf,
            nodeOn=ON,
            maximumDisplacement=max_disp,
            dof=2,
            region=inst.sets[monitor_set_name],
        )
    else:
        step_name = "Gravity_Static"
        mod.StaticStep(
            name=step_name,
            previous="Initial",
            description="Analise estatica gravitacional (%s)" % (rem_col or "Intact"),
            nlgeom=nlgeom_flag,
            initialInc=1.0,
            minInc=1.0e-5,
            maxInc=1.0,
        )

    if "F-Output-1" in mod.fieldOutputRequests:
        if elastoplastic:
            fo_vars = ("U", "RF", "SF", "S", "PEEQ")
        else:
            fo_vars = ("U", "RF", "SF", "S")
        mod.fieldOutputRequests["F-Output-1"].setValues(variables=fo_vars)

    mod.HistoryOutputRequest(
        name=hist_name,
        createStepName=step_name,
        region=inst.sets[monitor_set_name],
        variables=("U1", "U2", "UR3"),
    )

    # ------------------------------------------------------------------
    # 8. CONDICOES DE CONTORNO E CARREGAMENTOS DISTRIBUIDOS
    # ------------------------------------------------------------------
    mod.EncastreBC(
        name="BC_Base_Encastre",
        createStepName="Initial",
        region=inst.sets["BASE_SUPPORTS"],
    )

    dmg_suffix = "Vao1" if rem_col == "C11" else "Vaos12"
    und_suffix = "Vaos234" if rem_col == "C11" else "Vaos34"

    for f in range(1, 9):
        w_base = W_FLOOR_BASE if f < 8 else W_ROOF_BASE
        w_dmg = omega_damaged * w_base
        w_und = 1.00 * w_base

        mod.LineLoad(
            name="Load_F%d_%s" % (f, dmg_suffix),
            createStepName=step_name,
            region=inst.sets["LOAD_F%d_DAMAGED_BAYS" % f],
            comp2=-w_dmg,
            system=GLOBAL,
        )
        mod.LineLoad(
            name="Load_F%d_%s" % (f, und_suffix),
            createStepName=step_name,
            region=inst.sets["LOAD_F%d_UNDAMAGED_BAYS" % f],
            comp2=-w_und,
            system=GLOBAL,
        )

    return mod


def build_all_v3_models(n_elem_opt=DEFAULT_N_ELEM, save_cae=True):
    """Constroi os 5 modelos finais de entrega dentro de modelo_base_v3.cae."""
    profiles_dict = load_aisc_profiles()
    target_names = (
        "Portico_Intact",
        "Portico_C12_NC",
        "Portico_C12_WC",
        "Portico_C11_NC",
        "Portico_C11_WC",
    )

    # 1. Portico intacto (elastoplastico bilinear, Static General, NLGEOM=ON, Omega=1.00)
    build_frame_model(
        model_name="Portico_Intact",
        removed_column=None,
        nlgeom=True,
        elastoplastic=True,
        analysis_type="STATIC",
        n_elem=n_elem_opt,
        omega_damaged=1.00,
        profiles_dict=profiles_dict,
    )
    for extra in list(mdb.models.keys()):
        if extra not in target_names:
            del mdb.models[extra]

    # 2-3. Cenario C12 (pilar interno do 1o pavimento, Barra 2)
    build_frame_model(
        model_name="Portico_C12_NC",
        removed_column="C12",
        nlgeom=False,
        elastoplastic=True,
        analysis_type="RIKS",
        n_elem=n_elem_opt,
        omega_damaged=OMEGA_N_DAMAGED,
        profiles_dict=profiles_dict,
    )

    build_frame_model(
        model_name="Portico_C12_WC",
        removed_column="C12",
        nlgeom=True,
        elastoplastic=True,
        analysis_type="RIKS",
        n_elem=n_elem_opt,
        omega_damaged=OMEGA_N_DAMAGED,
        profiles_dict=profiles_dict,
    )

    # 4-5. Cenario C11 (pilar externo do 1o pavimento, Barra 1)
    build_frame_model(
        model_name="Portico_C11_NC",
        removed_column="C11",
        nlgeom=False,
        elastoplastic=True,
        analysis_type="RIKS",
        n_elem=n_elem_opt,
        omega_damaged=OMEGA_N_DAMAGED,
        profiles_dict=profiles_dict,
    )

    build_frame_model(
        model_name="Portico_C11_WC",
        removed_column="C11",
        nlgeom=True,
        elastoplastic=True,
        analysis_type="RIKS",
        n_elem=n_elem_opt,
        omega_damaged=OMEGA_N_DAMAGED,
        profiles_dict=profiles_dict,
    )

    # Auditoria de contagem de nos e elementos por modelo
    print("=== Resumo dos 5 modelos em modelo_base_v3.cae ===")
    for mname in target_names:
        p = mdb.models[mname].parts["Portico_8x4"]
        n_nodes = len(p.nodes)
        n_elems = len(p.elements)
        mat_names = list(mdb.models[mname].materials.keys())
        print("  %-18s | nos_usuario=%4d | elementos=%4d | mat=%s" % (
            mname, n_nodes, n_elems, ",".join(mat_names)))

    if save_cae:
        mdb.saveAs(pathName=CAE_OUTPUT_PATH)
        print("Modelo-base v3 salvo em:", CAE_OUTPUT_PATH)


if __name__ == "__main__":
    build_all_v3_models(n_elem_opt=DEFAULT_N_ELEM, save_cae=True)
