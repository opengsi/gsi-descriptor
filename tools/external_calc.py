#!/usr/bin/env python3
"""바깥 구현(Mordred·RDKit)으로 같은 입력을 계산한다.

    pip install rdkit mordredcommunity
    python3 tools/external_calc.py data/public/input.sdf > external.tsv

출력은 `레코드번호<TAB>이름<TAB>값` 으로, 우리 계산기와 같은 모양이다.
이름은 네 갈래로 붙는다.

    <이름>          Mordred. 수소를 뗀 그래프로 계산
    XH_<이름>       Mordred. 수소를 둔 채로 계산 (3D 계열은 이쪽이라야 나온다)
    RDKIT_<이름>    Mordred 에 없는 RDKit 디스크립터
    CRIPPEN_<유형>  Wildman-Crippen 원자형 개수

빌드에는 필요 없다. `tools/crosscheck.py` 가 이 출력을 받아 대조한다.

Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
SPDX-License-Identifier: Apache-2.0
"""
import sys

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import Descriptors, Descriptors3D, GraphDescriptors
from mordred import Calculator, descriptors

RDLogger.DisableLog("rdApp.*")
CALC = Calculator(descriptors, ignore_3D=False)

RDKIT_2D = {
    "Kappa1": GraphDescriptors.Kappa1,
    "Kappa2": GraphDescriptors.Kappa2,
    "Kappa3": GraphDescriptors.Kappa3,
    "HallKierAlpha": GraphDescriptors.HallKierAlpha,
    "BertzCT": GraphDescriptors.BertzCT,
    "BalabanJ": GraphDescriptors.BalabanJ,
    "Ipc": GraphDescriptors.Ipc,
    "LabuteASA": Descriptors.LabuteASA,
    "TPSA": Descriptors.TPSA,
    "MolLogP": Descriptors.MolLogP,
    "MolMR": Descriptors.MolMR,
    "MolWt": Descriptors.MolWt,
    "HeavyAtomMolWt": Descriptors.HeavyAtomMolWt,
    "ExactMolWt": Descriptors.ExactMolWt,
    "FractionCSP3": Descriptors.FractionCSP3,
    "NumValenceElectrons": Descriptors.NumValenceElectrons,
}
RDKIT_3D = {
    "PMI1": Descriptors3D.PMI1, "PMI2": Descriptors3D.PMI2,
    "PMI3": Descriptors3D.PMI3,
    "RadiusOfGyration": Descriptors3D.RadiusOfGyration,
    "Asphericity": Descriptors3D.Asphericity,
    "Eccentricity": Descriptors3D.Eccentricity,
    "InertialShapeFactor": Descriptors3D.InertialShapeFactor,
    "SpherocityIndex": Descriptors3D.SpherocityIndex,
    "NPR1": Descriptors3D.NPR1, "NPR2": Descriptors3D.NPR2,
}


def mark_3d(mol):
    """z 가 하나라도 0 이 아니면 3D 로 표시한다.

    SDF 머리글만 보고 2D 로 판정되면 Mordred 가 3D 계열을 통째로 건너뛴다.
    """
    if not mol.GetNumConformers():
        return
    conf = mol.GetConformer()
    if any(abs(conf.GetAtomPosition(i).z) > 1e-6
           for i in range(mol.GetNumAtoms())):
        conf.Set3D(True)


def crippen_patterns():
    """RDKit 이 가진 Wildman-Crippen 표를 읽어 SMARTS 를 돌려준다."""
    pats = []
    for line in open(RDConfig.RDDataDir + "/Crippen.txt"):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 4:
            continue
        p = Chem.MolFromSmarts(f[1].strip())
        if p is not None:
            pats.append((f[0].strip(), p))
    return pats


PATS = crippen_patterns()


def crippen_counts(mol):
    """원자마다 **먼저 맞는** 패턴이 이긴다 — RDKit 의 규칙과 같다."""
    full = Chem.AddHs(mol)                  # 수소에도 유형이 있다 (H1..H4)
    assigned = [None] * full.GetNumAtoms()
    for name, p in PATS:
        for match in full.GetSubstructMatches(p, uniquify=False):
            if assigned[match[0]] is None:
                assigned[match[0]] = name
    out = {}
    for t in assigned:
        k = "CRIPPEN_" + (t if t else "unknown")
        out[k] = out.get(k, 0) + 1
    return out


def emit(k, name, val):
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return
    sys.stdout.write("%d\t%s\t%.12g\n" % (k, name, val))


def main():
    if len(sys.argv) < 2:
        sys.stderr.write(__doc__)
        return 2
    supp = Chem.SDMolSupplier(sys.argv[1], removeHs=False, sanitize=True)
    bad = 0
    for k, mol in enumerate(supp):
        if mol is None:
            bad += 1
            continue
        try:
            heavy = Chem.RemoveHs(mol)
            mark_3d(heavy)
            mark_3d(mol)
            for name, val in zip(CALC.descriptors, CALC(heavy)):
                emit(k, str(name), val)
            for name, val in zip(CALC.descriptors, CALC(mol)):
                emit(k, "XH_" + str(name), val)
            for name, fn in list(RDKIT_2D.items()) + list(RDKIT_3D.items()):
                try:
                    emit(k, "RDKIT_" + name, fn(heavy))
                except Exception:
                    pass
            for t, c in sorted(crippen_counts(mol).items()):
                emit(k, t, c)
        except Exception as e:
            sys.stderr.write("rec%d 실패: %s\n" % (k, e))
            bad += 1
    sys.stderr.write("건너뛴 레코드 %d 개\n" % bad)
    return 0


if __name__ == "__main__":
    sys.exit(main())
