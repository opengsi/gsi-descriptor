#!/usr/bin/env python3
"""우리 태그 <-> 바깥 구현(Mordred·RDKit) 이름 대조표.

이름이 비슷하다고 같은 값이 아니다. 여기 적은 것은 **후보**일 뿐이고,
실제로 같은 값을 내는지는 `tools/crosscheck.py` 가 판정한다. 후보를
여럿 적어 두면 그중 맞는 것이 있는지 본다.

3,403 종 가운데 바깥에 짝이 있을 만한 것만 올렸다. CATS·Benson·Salmon·
Ammon·AlogP98·3D-RDF·WHIM·COMMA2 처럼 짝이 없는 계열은 빠져 있다.

Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
SPDX-License-Identifier: Apache-2.0
"""

MAP = {}


def add(tag, *cands):
    MAP.setdefault(tag, []).extend(cands)


# ---- 개수
for a, b in [("No_Total_atoms", "nHeavyAtom"), ("No_Total_bonds", "nBonds"),
             ("No_C", "nC"), ("No_N", "nN"), ("No_O", "nO"), ("No_S", "nS"),
             ("No_P", "nP"), ("No_F", "nF"), ("No_Cl", "nCl"),
             ("No_Br", "nBr"), ("No_I", "nI"), ("No_B", "nB"),
             ("No_H", "nH"), ("No_halogen_atoms", "nX"),
             ("No_Rings", "nRing"), ("No_Rotatable_bonds", "nRot"),
             ("No_H_bond_donors", "nHBDon"),
             ("No_H_bond_acceptors", "nHBAcc"),
             ("No_double_bonds", "nBondsD"), ("No_triple_bonds", "nBondsT"),
             ("No_single_bonds", "nBondsS"),
             ("Fraction_of_Rotatable_bonds", "RotRatio")]:
    add(a, b)
add("No_Aromatic_rings", "nARing", "naRing")
add("No_aromatic_bonds", "nAromBond", "nBondsA")
for k in range(3, 11):
    add("No_ring_%02d" % k, "n%dRing" % k)

# ---- 위상 지수
add("1st_Zagreb", "Zagreb1")
add("2nd_Zagreb", "Zagreb2")
add("Wiener_index", "WPath")
add("Balaban_index_JX", "BalabanJ")
add("Balaban_index_JY", "BalabanJ")
add("Eccentric_connectivity_index", "ECIndex")
add("Graph_diameter", "Diameter")
add("Graph_radius", "Radius")
add("Graph_Petitjean", "PetitjeanIndex", "TopoShapeIndex")
add("Xu", "Xu")
add("Global_topological_charge_index", "JGT10")
for a, b in [("IC", "IC"), ("SIC", "SIC"), ("BIC", "BIC"), ("CIC", "CIC")]:
    add(a, *[b + str(i) for i in range(6)])
for k in range(2, 6):
    add("Molecular_walk_count_%02d" % k, "MWC%02d" % k)
    add("Path_walk_%02d" % k, "MPC%d" % k, "piPC%d" % k)

# 연결성 지수 (단순 / 원자가)
CHI = [("00", "Xp-0d"), ("01", "Xp-1d"), ("02", "Xp-2d"),
       ("03_path", "Xp-3d"), ("04_path", "Xp-4d"), ("05_path", "Xp-5d"),
       ("03_cluster", "Xc-3d"), ("04_cluster", "Xc-4d"),
       ("04_path_cluster", "Xpc-4d")]
for suf, mor in CHI:
    add("Chi_" + suf, mor)
    add("VChi_" + suf, mor + "v")
for k in range(1, 4):
    add("Kier_alpha_%02d" % k, "Kier%d" % k)
    add("Kier_shape_%02d" % k, "Kier%d" % k)

# 갈베스 위상 전하 지수
for k in range(1, 11):
    add("Charge_index_%02d" % k, "GGI%d" % k, "JGI%d" % k)
    add("Bound_charge_index_%02d" % k, "JGI%d" % k, "GGI%d" % k)
    add("Valence_charge_index_%02d" % k, "GGI%d" % k, "JGI%d" % k)
    add("Valence_bound_charge_index_%02d" % k, "JGI%d" % k, "GGI%d" % k)

# ---- E-state 원자형 (이름이 그대로 겹친다)
EST = """SaaCH SaaN SaaNH SaaO SaaS SaaaC SaasC SaasN SdCH2 SdNH SdO SdS
SddC SddsN SddssS SdsCH SdsN SdssC SdssS SdsssP SsBr SsCH3 SsCl SsF SsI
SsNH2 SsNH3 SsOH SsPH2 SsSH SsSiH3 SssCH2 SssNH SssNH2 SssO SssPH SssS
SssSiH2 SsssCH SsssN SsssNH SsssP SsssSiH SssssC SssssN SssssSi SsssssP
StCH StN StsC""".split()
for e in EST:
    # `AI_*` 는 E-state 합이 아니다 (에테인에서 교과서 값 4 대신 3 이 나온다).
    # 같은 이름의 E-state 합은 `E_state_*` 쪽이다
    add("E_state_" + e, e)
# 수소 E-state 합. Mordred 는 같은 이름 앞에 N 이 아니라 S 를 쓴다
for e in ("SHaaCH SHaaNH SHdCH2 SHdNH SHdsCH SHsNH2 SHsNH3 SHsOH SHsSH "
          "SHssNH SHssNH2 SHsssNH SHtCH").split():
    add("E_state_" + e, e)

# ---- 3D-MoRSE. 가중치 이름만 다르다
MORSE_W = {"Un": "", "Mass": "m", "Pol": "p", "Vdw": "v", "En": "se"}
for ours, mor in MORSE_W.items():
    for s in range(2, 33):
        add("3D_MoRSE_%s_%d.0" % (ours, s), "Mor%02d%s" % (s, mor))

# ---- 자기상관. 모로-브로토 / 모란 / 기어리
AUTO_W = {"mass": ["m"], "polarizability": ["p"], "VDW_radius": ["v"],
          "electronegativity": ["se", "pe", "are"], "E_state": ["s"],
          "MPEOE_charge": ["c"]}
for ours, mors in AUTO_W.items():
    for k in range(0, 9):
        for w in mors:
            add("Auto_Moreau_Bruto_%02d_%s" % (k, ours), "ATS%d%s" % (k, w),
                "ATSC%d%s" % (k, w))
            if k >= 1:
                add("Auto_Moran_%02d_%s" % (k, ours), "MATS%d%s" % (k, w))
                add("Auto_Geary_%02d_%s" % (k, ours), "GATS%d%s" % (k, w))

# ---- CPSA (전하 모형이 달라 갈릴 수 있다 — 그래도 대 본다)
for k in (1, 2, 3):
    for fam in ("PPSA", "PNSA", "DPSA", "FPSA", "FNSA", "WPSA", "WNSA"):
        add("%s%d" % (fam, k), "%s%d" % (fam, k))
add("RNCS", "RNCS")
add("RPCS", "RPCS")
add("Relative_negative_charge", "RNCG")
add("Relative_positive_charge", "RPCG")

# ---- 3D 모양 (RDKit 쪽에서 가져온다)
add("PMI_1st", "RDKIT_PMI1")
add("PMI_2nd", "RDKIT_PMI2")
add("PMI_3rd", "RDKIT_PMI3")
add("Radius_of_gyration", "RDKIT_RadiusOfGyration")
add("3D_asphericity", "RDKIT_Asphericity")
add("3D_molecular_eccentricity", "RDKIT_Eccentricity")
add("Inertial_shape_factor", "RDKIT_InertialShapeFactor")
add("Gravitational_indice_1", "GRAV", "GRAVp")
add("Gravitational_indice_2", "GRAVp", "GRAV")

# ---- 기타
add("Ovality_VDW", "RDKIT_SpherocityIndex")   # 모양 지표끼리 맞는지만 본다
add("TE_all_pairs", "TopoPSA")                 # 이름이 비슷한 것끼리

# ---- Wildman-Crippen 원자형 개수. 이름이 그대로 겹친다
CRIP = ("C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11 C12 C13 C14 C15 C16 C17 C18 C19 "
        "C20 C21 C22 C23 C24 C25 C26 C27 CS "
        "N1 N2 N3 N4 N5 N6 N7 N8 N9 N10 N11 N12 N13 N14 NS "
        "O1 O2 O3 O4 O5 O6 O7 O8 O9 O10 O11 O12 OS "
        "S1 S2 S3 P F Cl Br I Hal Me1 Me2 H1 H2 H3 H4 HS").split()
for c in CRIP:
    add("SlogP_" + c, "CRIPPEN_" + c)

# ---- RDKit 쪽 후보 더하기 (Mordred 와 정의가 다른 것들)
for k in range(1, 4):
    add("Kier_alpha_%02d" % k, "RDKIT_Kappa%d" % k)
    add("Kier_shape_%02d" % k, "RDKIT_Kappa%d" % k)
add("Balaban_index_JX", "RDKIT_BalabanJ")
add("Balaban_index_JY", "RDKIT_BalabanJ")
add("Kier_steric_descriptor", "RDKIT_HallKierAlpha")
add("Graph_vertex_complexity", "RDKIT_BertzCT")
add("Graph_distance_complexity", "RDKIT_BertzCT", "RDKIT_Ipc")

# ---- 수소를 둔 채 돌린 Mordred (`XH_`). 3D 계열은 이쪽이라야 값이 나온다
for tag in list(MAP):
    if tag.startswith("3D_MoRSE_") or tag[:4] in ("PPSA", "PNSA", "DPSA",
                                                  "FPSA", "FNSA", "WPSA",
                                                  "WNSA") or tag in (
            "RNCS", "RPCS", "Gravitational_indice_1",
            "Gravitational_indice_2"):
        MAP[tag] = MAP[tag] + ["XH_" + c for c in MAP[tag]]

# 모든 태그에 수소 포함 계산(`XH_`) 을 후보로 덧붙인다. 어느 쪽이 맞는지는
# 대조가 고른다 — 우리 계산기는 수소를 원자로 세지 않지만, 바깥 구현이
# 어떤 그래프를 보는지는 디스크립터마다 다르다.
for tag in list(MAP):
    cs = MAP[tag]
    MAP[tag] = cs + ["XH_" + c for c in cs if not c.startswith(("XH_", "RDKIT_", "CRIPPEN_"))]
