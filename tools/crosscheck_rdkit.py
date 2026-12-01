#!/usr/bin/env python3
"""RDKit 으로 같은 입력의 디스크립터를 계산한다 — 독립 구현과의 대조용.

    pip install rdkit
    python3 tools/crosscheck_rdkit.py data/public/input.sdf > rdkit.tsv
    python3 -I tools/three_way.py out-public.tsv \
            data/public/reference.sdf rdkit.tsv

출력은 `레코드번호<TAB>태그<TAB>값` 으로, `gsi-calc` 와 같은 모양이다.
**정의가 표준인 것만** 고른다 — 이름이 같아도 정의가 다르면 비교가 뜻이
없다. RDKit 은 빌드·검증에 필요하지 않고 이 대조에만 쓴다.

값이 다르다고 RDKit 이 자동으로 옳은 것은 아니다. 실제로 `No_Rings` 는
RDKit 쪽이 다리걸친 고리계를 과다 계수한다 (대칭화 SSSR).

Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
SPDX-License-Identifier: Apache-2.0
"""
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors, GraphDescriptors, Lipinski

RDLogger.DisableLog("rdApp.*")

EL = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "Si"]


def calc(mol):
    out = {}
    out["No_Total_atoms"] = mol.GetNumAtoms()
    out["No_Total_bonds"] = mol.GetNumBonds()
    cnt = {}
    for a in mol.GetAtoms():
        cnt[a.GetSymbol()] = cnt.get(a.GetSymbol(), 0) + 1
    out["No_H"] = cnt.get("H", 0) + sum(a.GetTotalNumHs() for a in mol.GetAtoms())
    for e in EL:
        out["No_" + e] = cnt.get(e, 0)

    out["No_Rings"] = rdMolDescriptors.CalcNumRings(mol)
    out["No_Aromatic_rings"] = rdMolDescriptors.CalcNumAromaticRings(mol)
    out["No_Rotatable_bonds"] = rdMolDescriptors.CalcNumRotatableBonds(mol, strict=True)
    out["No_H_bond_donors"] = Lipinski.NumHDonors(mol)
    out["No_H_bond_acceptors"] = Lipinski.NumHAcceptors(mol)

    # 위상 지수 — 중원자만 본다
    heavy = Chem.RemoveHs(Chem.Mol(mol))
    D = Chem.GetDistanceMatrix(heavy)
    n = heavy.GetNumAtoms()
    out["Wiener_index"] = sum(D[i][j] for i in range(n) for j in range(i + 1, n))
    deg = [a.GetDegree() for a in heavy.GetAtoms()]
    out["1st_Zagreb"] = sum(d * d for d in deg)
    out["2nd_Zagreb"] = sum(b.GetBeginAtom().GetDegree() * b.GetEndAtom().GetDegree()
                            for b in heavy.GetBonds())
    out["Platt_number"] = sum(b.GetBeginAtom().GetDegree() + b.GetEndAtom().GetDegree() - 2
                              for b in heavy.GetBonds())
    out["Chi_00"] = GraphDescriptors.Chi0(heavy)
    out["Chi_01"] = GraphDescriptors.Chi1(heavy)
    # RDKit 의 Kappa 는 Hall-Kier alpha 보정이 들어간 값이다 — 우리 쪽에서
    # 짝이 되는 것은 `Kier_shape_*` 가 아니라 `Kier_alpha_*` 다.
    out["Kier_alpha_01"] = GraphDescriptors.Kappa1(heavy)
    out["Kier_alpha_02"] = GraphDescriptors.Kappa2(heavy)
    out["Kier_alpha_03"] = GraphDescriptors.Kappa3(heavy)
    out["Balaban_index_JX"] = GraphDescriptors.BalabanJ(heavy)
    return out


def main():
    supp = Chem.SDMolSupplier(sys.argv[1], removeHs=False, sanitize=True)
    bad = 0
    for k, mol in enumerate(supp):
        if mol is None:
            bad += 1
            continue
        try:
            d = calc(mol)
        except Exception as e:           # RDKit 이 못 다루는 레코드는 건너뛴다
            sys.stderr.write("rec%d 실패: %s\n" % (k, e))
            bad += 1
            continue
        for t in sorted(d):
            v = d[t]
            sys.stdout.write("%d\t%s\t%s\n"
                             % (k, t, v if isinstance(v, int) else "%.10g" % v))
    sys.stderr.write("읽지 못한 레코드 %d 개\n" % bad)


if __name__ == "__main__":
    main()
