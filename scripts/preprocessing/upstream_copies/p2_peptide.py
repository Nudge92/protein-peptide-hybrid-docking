"""P2 펩타이드 분면 — HADDOCK3 로 p53 TAD 를 MDM2 에 도킹한다.

목적은 하나다: **"펩타이드엔 고전 도킹보다 공폴딩이 낫다"를 직접 검증한다.**
그래서 P1b 공폴딩과 **같은 정답·같은 지표**로 채점한다 (DockQ, 인터페이스 RMSD,
CAPRI 구간). 지표가 다르면 비교가 성립하지 않는다.

입력 규칙:
- 수용체: P1a 가 정리한 1YCR 사슬 A (manifest 로 받는다)
- 리간드: p53 TAD 펩타이드. **결합 형태를 주지 않는다** — 그게 공폴딩과의 비교
  지점이다. 두 출발점을 조건축으로 둔다:
    `unbound_extended` : 서열에서 만든 extended conformer (고전 도킹의 현실 조건)
    `bound_from_1ycr`  : 1YCR 의 펩타이드 좌표 (상한. 정답을 주고 재현하는지 보는 것)
- 활성 잔기: P1a 가 계산한 핫스팟(p53 Phe19/Trp23/Leu26) 과, 그 서브포켓에서
  5 Å 안에 있는 MDM2 잔기. **손으로 고르지 않는다.**

HADDOCK3 는 이 머신에서 docker 이미지로 돈다 (CNS 포함). 실패하면 3회까지 시도하고,
그 뒤에는 이유를 기록하고 멈춘다 — 조용한 우회로를 만들지 않는다.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any, Sequence

from .. import convert as C
from .. import manifest as M
from ..stages import StageContext

#: 활성 잔기 선정: 핫스팟 서브포켓 중심에서 이 거리 안의 MDM2 잔기
ACTIVE_RESIDUE_CUTOFF = 5.0
MAX_ATTEMPTS = 3


# --------------------------------------------------------------- 입력 준비


def _mdm2_active_residues(receptor_pdb: Path, hotspots: dict[str, Sequence[float]],
                          cutoff: float = ACTIVE_RESIDUE_CUTOFF) -> list[int]:
    """핫스팟 서브포켓 근처의 MDM2 잔기 번호. 코드가 고른다."""
    hits: dict[int, float] = {}
    for line in receptor_pdb.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM"):
            continue
        if (line[76:78].strip() or line[12:16].strip()[:1]).upper() == "H":
            continue
        try:
            resi = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        for c in hotspots.values():
            d = math.dist(xyz, tuple(c))
            if d <= cutoff and d < hits.get(resi, math.inf):
                hits[resi] = d
    return sorted(hits)


def _peptide_pdb(ctx: StageContext, source: str, workdir: Path) -> dict:
    """펩타이드 출발 구조. 두 조건을 만든다."""
    import gemmi
    from rdkit import Chem
    from rdkit.Chem import AllChem

    workdir.mkdir(parents=True, exist_ok=True)
    raw = Path(ctx.cfg("paths", "raw", default="data/raw")) / "pdb"
    ref = ctx.target["receptor"]["pdb_id"]
    summary = json.loads((raw / "summary_all.json").read_text(encoding="utf-8"))
    p53_chain = None
    for pe in summary[ref]["polymer_entities"]:
        if "P04637" in (pe.get("uniprot") or []):
            p53_chain = pe["auth_asym_ids"][0]

    if source == "bound_from_1ycr":
        st = gemmi.read_structure(str(raw / f"{ref}.cif"))
        st.setup_entities()
        st.remove_ligands_and_waters()
        st.remove_hydrogens()
        model = st[0]
        for name in [c.name for c in model]:
            if name != p53_chain:
                model.remove_chain(name)
        for ch in model:
            ch.name = "B"
        st.setup_entities()
        out = workdir / "peptide_bound.pdb"
        st.write_pdb(str(out))
        return {"path": str(out), "source": source,
                "note": "1YCR 의 펩타이드 좌표. 정답을 주고 재현하는지 보는 상한 조건"}

    # unbound_extended: 서열에서 만든다. 결합 형태를 주지 않는다.
    peptides = M.ligands(ctx.data, "peptide")
    seq = peptides[0]["sequence"]
    mol = Chem.MolFromSequence(seq)
    if mol is None:
        raise RuntimeError(f"RDKit 이 서열을 못 읽는다: {seq}")
    mol = Chem.AddHs(mol)
    embedded = False
    for attempt in range(3):
        params = AllChem.ETKDGv3()
        params.randomSeed = 1 + attempt
        params.useRandomCoords = attempt > 0
        params.maxIterations = 2000
        params.enforceChirality = False
        if AllChem.EmbedMolecule(mol, params) == 0:
            embedded = True
            break
    if not embedded:
        raise RuntimeError("펩타이드 extended conformer 임베딩 실패 (3회)")
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    out = workdir / "peptide_unbound.pdb"
    Chem.MolToPDBFile(Chem.RemoveHs(mol), str(out))

    # ★RDKit 은 잔기를 1..N 으로 번호 붙인다. 그런데 활성 잔기 제약(AIR)은 p53 의
    # 실제 번호(Phe19/Trp23/Leu26)를 가리키고 정답 구조도 17..29 다. 번호를 맞추지
    # 않으면 **제약이 하나도 걸리지 않아 무작위 도킹이 된다** — 실제로 그렇게 돌려
    # iRMSD 49 Å, fnat 0.000 이 나왔다. 그걸 'HADDOCK 은 펩타이드를 못 한다' 로
    # 읽었으면 틀린 결론이었다.
    # 구성체 서열의 마지막 잔기를 정답의 마지막 모델링 잔기(29)에 맞춘다.
    start = 29 - len(seq) + 1
    text = []
    for line in out.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM", "HETATM")) and len(line) > 26:
            resi = int(line[22:26])
            line = line[:21] + "B" + f"{start + resi - 1:4d}" + line[26:]
        text.append(line)
    out.write_text("\n".join(text) + "\n", encoding="utf-8")
    return {"path": str(out), "source": source,
            "renumbered_to": f"{start}..{start + len(seq) - 1}",
            "note": ("서열에서 만든 extended conformer. 고전 도킹의 현실 조건. "
                     f"잔기 번호를 {start}..{start + len(seq) - 1} 로 맞췄다 — "
                     "RDKit 기본 1..N 으로 두면 AIR 제약이 걸리지 않는다")}


def _check_restraints_match(pdb_a: Path, pdb_b: Path, active_rec: Sequence[int],
                            active_lig: Sequence[int]) -> dict:
    """AIR 제약이 실제 구조의 잔기를 가리키는지 **먼저 확인한다.**

    번호가 어긋나면 HADDOCK 은 오류를 내지 않고 그냥 제약 없이 도킹한다. 그 결과는
    "펩타이드 도킹은 안 된다"처럼 보이지만 실제로는 제약이 걸리지 않은 것이다
    (한 번 그렇게 iRMSD 49 Å 을 얻었다). 그래서 돌리기 전에 검사한다.
    """
    def resids(path: Path, chain: str) -> set[int]:
        out = set()
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith(("ATOM", "HETATM")) and len(line) > 26:
                if line[21] == chain:
                    try:
                        out.add(int(line[22:26]))
                    except ValueError:
                        pass
        return out

    have_a = resids(pdb_a, "A")
    have_b = resids(pdb_b, "B")
    missing_a = sorted(set(active_rec) - have_a)
    missing_b = sorted(set(active_lig) - have_b)
    return {"ok": not missing_a and not missing_b,
            "missing_receptor_resids": missing_a,
            "missing_ligand_resids": missing_b,
            "receptor_resid_range": [min(have_a), max(have_a)] if have_a else None,
            "ligand_resid_range": [min(have_b), max(have_b)] if have_b else None}


def _ambig_tbl(active_rec: Sequence[int], active_lig: Sequence[int],
               out: Path) -> Path:
    """HADDOCK 모호 거리 제약(AIR). 활성 잔기 쌍을 2.0 Å 이내로 끌어당긴다."""
    lines = []
    for a in active_rec:
        others = " or ".join(f"(resid {b} and segid B)" for b in active_lig)
        lines.append(
            f"assign (resid {a} and segid A) ({others}) 2.0 2.0 0.0\n")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("!\n".join(lines), encoding="utf-8")
    return out


def _haddock_config(workdir: Path, receptor: Path, peptide: Path, ambig: Path,
                    *, n_rigid: int, n_final: int, seed: int) -> Path:
    """HADDOCK3 설정. **경로는 전부 상대경로다.**

    컨테이너는 작업 디렉터리만 /data 로 보므로 절대경로를 쓰면 컨테이너 안에서
    존재하지 않는다. 그래서 입력 파일을 작업 디렉터리에 모아 두고 이름만 쓴다.
    """
    cfg = workdir / "docking.cfg"
    cfg.write_text(f"""# HADDOCK3 — MDM2(사슬 A) + p53 TAD(사슬 B)
# 펩타이드 도킹이므로 rigidbody 샘플링을 키우고 flexref 를 반드시 거친다.
# caprieval 을 단계마다 넣어 어느 단계에서 좋아지는지 본다 (한 번만 보면 모른다).
# 반복 모듈은 **같은 헤더를 여러 번** 쓴다. [caprieval.1] 같은 점 표기는 이 버전에서
# ConfigFormatError 로 거부된다 (haddock3 2026.11.0).
run_dir = "run"
mode = "local"
ncores = 4
postprocess = false
clean = true

molecules = [
    "{receptor.name}",
    "{peptide.name}",
]

[topoaa]

[rigidbody]
ambig_fname = "{ambig.name}"
sampling = {n_rigid}
# 파라미터 이름은 randremoval 이다 (randomremoval 로 쓰면 ConfigurationError).
# false = 모호 제약을 무작위로 빼지 않는다 — 활성 잔기를 코드가 고른 상태이므로
# 전부 쓰는 것이 의도다.
randremoval = false
iniseed = {seed}

[caprieval]
reference_fname = "reference.pdb"

[seletop]
select = {n_final}

[flexref]
ambig_fname = "{ambig.name}"

[caprieval]
reference_fname = "reference.pdb"

[emref]
ambig_fname = "{ambig.name}"

[caprieval]
reference_fname = "reference.pdb"
""", encoding="utf-8")
    return cfg


def _reference_complex(ctx: StageContext, workdir: Path) -> Path:
    """정답 복합체 (1YCR A+B). P1b 와 같은 정답을 쓴다."""
    import gemmi

    raw = Path(ctx.cfg("paths", "raw", default="data/raw")) / "pdb"
    ref = ctx.target["receptor"]["pdb_id"]
    summary = json.loads((raw / "summary_all.json").read_text(encoding="utf-8"))
    keep = {}
    for pe in summary[ref]["polymer_entities"]:
        up = pe.get("uniprot") or []
        if "Q00987" in up:
            keep[pe["auth_asym_ids"][0]] = "A"
        elif "P04637" in up:
            keep[pe["auth_asym_ids"][0]] = "B"
    st = gemmi.read_structure(str(raw / f"{ref}.cif"))
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_hydrogens()
    model = st[0]
    for name in [c.name for c in model]:
        if name not in keep:
            model.remove_chain(name)
    for ch in model:
        ch.name = keep[ch.name]
    st.setup_entities()
    out = workdir / "reference.pdb"
    out.parent.mkdir(parents=True, exist_ok=True)
    st.write_pdb(str(out))
    return out


# ----------------------------------------------------------------- 실행


def _run_haddock(cfg: Path, workdir: Path) -> dict:
    """docker 이미지로 HADDOCK3 실행. 최대 3회 시도."""
    repo = Path(__file__).resolve().parents[3]
    wrapper = repo / "scripts" / "haddock" / "haddock3_run.sh"
    attempts = []
    for i in range(MAX_ATTEMPTS):
        t0 = time.time()
        # 래퍼는 작업 디렉터리를 cd 하므로 **절대경로**를 넘긴다. 상대경로를 넘기면
        # subprocess 의 cwd 가 이미 그 디렉터리라 경로가 이중 적용돼 cd 가 실패한다.
        proc = subprocess.run([str(wrapper), str(workdir.resolve()), cfg.name],
                              cwd=workdir, capture_output=True, text=True)
        dt = round(time.time() - t0, 1)
        run_dir = workdir / "run"
        ok = run_dir.is_dir() and any(run_dir.glob("*caprieval*"))
        attempts.append({"attempt": i + 1, "returncode": proc.returncode,
                         "runtime_s": dt, "ok": ok,
                         "stdout_tail": proc.stdout[-1200:],
                         "stderr_tail": proc.stderr[-1200:]})
        if ok:
            return {"ok": True, "attempts": attempts, "run_dir": str(run_dir)}
        if run_dir.exists():
            shutil.rmtree(run_dir, ignore_errors=True)
    return {"ok": False, "attempts": attempts,
            "reason": ("HADDOCK3 가 3회 모두 caprieval 결과를 내지 못했다. "
                       "stderr_tail 을 보라. 조용한 우회로를 만들지 않는다.")}


def _parse_capri(run_dir: Path) -> list[dict]:
    """HADDOCK3 의 caprieval 모듈 출력을 읽는다 (capri_ss.tsv)."""
    rows = []
    for tsv in sorted(run_dir.rglob("capri_ss.tsv")):
        stage = tsv.parent.name
        lines = tsv.read_text(encoding="utf-8").splitlines()
        if len(lines) < 2:
            continue
        head = lines[0].split("\t")
        for line in lines[1:]:
            vals = line.split("\t")
            rec = dict(zip(head, vals))
            out = {"stage": stage, "model": rec.get("model")}
            for k_src, k_dst in (("dockq", "dockq"), ("irmsd", "irmsd"),
                                 ("lrmsd", "lrmsd"), ("fnat", "fnat"),
                                 ("score", "haddock_score")):
                try:
                    out[k_dst] = float(rec.get(k_src))
                except (TypeError, ValueError):
                    out[k_dst] = None
            d = out.get("dockq")
            out["capri"] = (None if d is None else
                            "high" if d >= 0.80 else "medium" if d >= 0.49
                            else "acceptable" if d >= 0.23 else "incorrect")
            rows.append(out)
    return rows


def run(ctx: StageContext, *, n_rigid: int = 200, n_final: int = 20) -> dict:
    site_json = json.loads(ctx.upstream("p1", "binding_site").read_text(encoding="utf-8"))
    hotspots = {k: tuple(v) for k, v in site_json["hotspot_centroids"].items()}
    receptor = Path(ctx.upstream("p1", "receptor_prepared"))

    base = ctx.workdir / "haddock"
    base.mkdir(parents=True, exist_ok=True)
    reference = _reference_complex(ctx, base)
    active_rec = _mdm2_active_residues(receptor, hotspots)
    # p53 쪽 활성 잔기 = 핫스팟 잔기 번호 (PHE19 -> 19)
    active_lig = sorted(int(re.sub(r"\D", "", k)) for k in hotspots)

    results: dict[str, Any] = {
        "active_residues_mdm2": active_rec,
        "active_residues_p53": active_lig,
        "active_selection_rule": (
            f"MDM2 쪽은 p53 핫스팟 서브포켓 중심에서 {ACTIVE_RESIDUE_CUTOFF} Å 안의 "
            "잔기를 코드가 고른다. p53 쪽은 P1a 가 확정한 Phe19/Trp23/Leu26."),
        "reference": str(reference),
        "conditions": {},
    }

    for source in ("unbound_extended", "bound_from_1ycr"):
        wd = base / source
        wd.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(reference, wd / "reference.pdb")
        try:
            pep = _peptide_pdb(ctx, source, wd)
        except Exception as exc:
            results["conditions"][source] = {"ok": False, "reason": str(exc)[:300]}
            continue
        rec_copy = wd / "receptor.pdb"
        shutil.copyfile(receptor, rec_copy)
        pep_local = wd / Path(pep["path"]).name
        if Path(pep["path"]).resolve() != pep_local.resolve():
            shutil.copyfile(pep["path"], pep_local)
            pep["path"] = str(pep_local)
        check = _check_restraints_match(rec_copy, Path(pep["path"]),
                                        active_rec, active_lig)
        entry_check = check
        if not check["ok"]:
            results["conditions"][source] = {
                "ok": False, "peptide": pep, "restraint_check": check,
                "reason": ("AIR 제약이 가리키는 잔기가 구조에 없다. 이 상태로 돌리면 "
                           "HADDOCK 은 오류 없이 제약 없는 무작위 도킹을 한다. "
                           "번호를 맞추고 다시 돌려라.")}
            continue
        ambig = _ambig_tbl(active_rec, active_lig, wd / "ambig.tbl")
        cfg = _haddock_config(wd, rec_copy, Path(pep["path"]), ambig,
                              n_rigid=n_rigid, n_final=n_final,
                              seed=int(ctx.cfg("seed", default=1)))
        res = _run_haddock(cfg, wd)
        entry: dict[str, Any] = {"peptide": pep, "restraint_check": entry_check,
                                 "haddock": {
            k: v for k, v in res.items() if k != "attempts"},
            "attempts": [{k: a[k] for k in ("attempt", "returncode", "runtime_s", "ok")}
                         for a in res["attempts"]]}
        if res["ok"]:
            rows = _parse_capri(Path(res["run_dir"]))
            entry["capri_rows"] = rows
            best = max((r for r in rows if r.get("dockq") is not None),
                       key=lambda r: r["dockq"], default=None)
            entry["best"] = best
            by_stage = {}
            for r in rows:
                if r.get("dockq") is None:
                    continue
                by_stage.setdefault(r["stage"], []).append(r["dockq"])
            entry["dockq_by_stage"] = {
                k: {"n": len(v), "max": round(max(v), 3),
                    "median": round(sorted(v)[len(v) // 2], 3)}
                for k, v in by_stage.items()}
        else:
            entry["reason"] = res.get("reason")
            entry["stderr_tail"] = res["attempts"][-1]["stderr_tail"]
        results["conditions"][source] = entry

    (ctx.workdir / "haddock_summary.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return results
