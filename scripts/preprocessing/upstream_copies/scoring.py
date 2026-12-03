"""단백질-펩타이드 복합체 예측을 결정구조로 채점한다.

지표
----
LRMSD : 수용체를 겹친 뒤의 펩타이드 CA RMSD (Å)
iRMSD : 계면 잔기 CA RMSD (Å)
Fnat  : 결정구조의 수용체-펩타이드 접촉 중 예측이 되살린 비율
DockQ : 위 셋을 합친 표준 점수 (0~1)

규칙
----
- 성공 판정은 종료 코드가 아니라 파일 존재와 좌표 유효성으로 한다.
- 잔기 대응은 서열 정렬로 찾는다. 번호가 같다고 가정하지 않는다.
"""
from __future__ import annotations

import numpy as np
import biotite.structure as struc
import biotite.structure.io.pdbx as pdbx
import biotite.sequence as seq
import biotite.sequence.align as align

CONTACT_CUTOFF = 5.0  # Å, 중원자 기준


# --------------------------------------------------------------------------- 입출력

def load_cif(path: str) -> struc.AtomArray:
    f = pdbx.CIFFile.read(path)
    arr = pdbx.get_structure(f, model=1)
    return arr[struc.filter_amino_acids(arr) & (arr.element != "H")]


def pick_chains(arr: struc.AtomArray, rec: str, pep: str):
    r = arr[arr.chain_id == rec]
    p = arr[arr.chain_id == pep]
    if r.array_length() == 0:
        raise ValueError(f"수용체 사슬 '{rec}' 없음 (있는 사슬: {sorted(set(arr.chain_id))})")
    if p.array_length() == 0:
        raise ValueError(f"펩타이드 사슬 '{pep}' 없음 (있는 사슬: {sorted(set(arr.chain_id))})")
    return r, p


def ca_sequence(arr: struc.AtomArray):
    """(ProteinSequence, CA AtomArray) — 잔기 순서대로."""
    ca = arr[arr.atom_name == "CA"]
    letters = []
    for rn in ca.res_name:
        try:
            letters.append(seq.ProteinSequence.convert_letter_3to1(rn))
        except KeyError:
            letters.append("X")
    return seq.ProteinSequence("".join(letters).replace("X", "A")), ca, "".join(letters)


# --------------------------------------------------------------------------- 대응 찾기

def match_by_sequence(arr_a: struc.AtomArray, arr_b: struc.AtomArray):
    """두 사슬의 CA를 서열 정렬로 1:1 대응시킨다. -> (ca_a, ca_b) 같은 길이."""
    sa, ca_a, _ = ca_sequence(arr_a)
    sb, ca_b, _ = ca_sequence(arr_b)
    if len(sa) == 0 or len(sb) == 0:
        raise ValueError("CA 원자가 없다")
    matrix = align.SubstitutionMatrix.std_protein_matrix()
    alns = align.align_optimal(sa, sb, matrix, gap_penalty=(-10, -1), terminal_penalty=False)
    trace = alns[0].trace
    keep = (trace[:, 0] >= 0) & (trace[:, 1] >= 0)
    ia, ib = trace[keep, 0], trace[keep, 1]
    return ca_a[ia], ca_b[ib]


# --------------------------------------------------------------------------- 지표

def _contact_residue_pairs(rec: struc.AtomArray, pep: struc.AtomArray, cutoff=CONTACT_CUTOFF):
    """결정구조에서 접촉한 (수용체 잔기 인덱스, 펩타이드 잔기 인덱스) 집합.
    인덱스는 각 사슬 안에서 잔기 순서(0부터)."""
    rec_resid = struc.get_residues(rec)[0]
    pep_resid = struc.get_residues(pep)[0]
    r_map = {rid: i for i, rid in enumerate(rec_resid)}
    p_map = {rid: i for i, rid in enumerate(pep_resid)}
    cell = struc.CellList(rec, cell_size=cutoff)
    pairs = set()
    for j in range(pep.array_length()):
        hits = cell.get_atoms(pep.coord[j], radius=cutoff)
        hits = hits[hits >= 0]
        for i in hits:
            pairs.add((r_map[rec.res_id[i]], p_map[pep.res_id[j]]))
    return pairs


def score_pair(ref_path, pred_path, rec_chain, pep_chain,
               pred_rec_chain="A", pred_pep_chain="B"):
    """결정구조 1개 vs 예측 1개 -> dict"""
    ref = load_cif(ref_path)
    pred = load_cif(pred_path)
    ref_rec, ref_pep = pick_chains(ref, rec_chain, pep_chain)
    pred_rec, pred_pep = pick_chains(pred, pred_rec_chain, pred_pep_chain)

    # 1) 수용체 CA 대응 -> 겹치기 변환
    ca_ref_r, ca_pred_r = match_by_sequence(ref_rec, pred_rec)
    _, transform = struc.superimpose(ca_ref_r, ca_pred_r)
    rec_rmsd = float(struc.rmsd(ca_ref_r, transform.apply(ca_pred_r)))

    # 2) 그 변환을 예측 전체에 적용
    pred_pep_fit = transform.apply(pred_pep)
    pred_rec_fit = transform.apply(pred_rec)

    # 3) LRMSD — 펩타이드 CA
    ca_ref_p, ca_pred_p = match_by_sequence(ref_pep, pred_pep_fit)
    n_pep = ca_ref_p.array_length()
    lrmsd = float(struc.rmsd(ca_ref_p, ca_pred_p)) if n_pep else float("nan")

    # 4) Fnat — 결정구조 접촉을 예측이 되살렸는지
    native = _contact_residue_pairs(ref_rec, ref_pep)
    # 예측 쪽 접촉을 '결정구조 잔기 인덱스' 공간으로 옮기기 위해 대응표를 만든다
    ca_rr, ca_pr = match_by_sequence(ref_rec, pred_rec_fit)
    ca_rp, ca_pp = match_by_sequence(ref_pep, pred_pep_fit)
    rec_resid_ref = list(struc.get_residues(ref_rec)[0])
    pep_resid_ref = list(struc.get_residues(ref_pep)[0])
    rec_pred2ref = {int(b): rec_resid_ref.index(int(a)) for a, b in zip(ca_rr.res_id, ca_pr.res_id)}
    pep_pred2ref = {int(b): pep_resid_ref.index(int(a)) for a, b in zip(ca_rp.res_id, ca_pp.res_id)}
    pred_pairs_raw = _contact_residue_pairs(pred_rec_fit, pred_pep_fit)
    pred_rec_resid = list(struc.get_residues(pred_rec_fit)[0])
    pred_pep_resid = list(struc.get_residues(pred_pep_fit)[0])
    pred_pairs = set()
    for ri, pi in pred_pairs_raw:
        rr = rec_pred2ref.get(int(pred_rec_resid[ri]))
        pp = pep_pred2ref.get(int(pred_pep_resid[pi]))
        if rr is not None and pp is not None:
            pred_pairs.add((rr, pp))
    fnat = len(native & pred_pairs) / len(native) if native else float("nan")

    # 5) iRMSD — 결정구조 계면 잔기만 모아 다시 겹치기
    iface_rec = {r for r, _ in native}
    iface_pep = {p for _, p in native}
    sel_r = np.isin([rec_resid_ref.index(int(x)) for x in ca_rr.res_id], list(iface_rec))
    sel_p = np.isin([pep_resid_ref.index(int(x)) for x in ca_rp.res_id], list(iface_pep))
    if sel_r.sum() + sel_p.sum() >= 3:
        fixed = ca_rr[sel_r] + ca_rp[sel_p]
        mobile = ca_pr[sel_r] + ca_pp[sel_p]
        fitted, _ = struc.superimpose(fixed, mobile)
        irmsd = float(struc.rmsd(fixed, fitted))
    else:
        irmsd = float("nan")

    dockq = float("nan")
    if not (np.isnan(fnat) or np.isnan(irmsd) or np.isnan(lrmsd)):
        dockq = (fnat + 1 / (1 + (irmsd / 1.5) ** 2) + 1 / (1 + (lrmsd / 8.5) ** 2)) / 3

    return dict(rec_superpose_rmsd=rec_rmsd, lrmsd=lrmsd, irmsd=irmsd, fnat=fnat,
                dockq=dockq, n_pep_matched=n_pep, n_native_contacts=len(native),
                n_pred_contacts=len(pred_pairs))
