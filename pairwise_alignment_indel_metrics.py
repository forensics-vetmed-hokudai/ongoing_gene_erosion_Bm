#!/usr/bin/env python3

from __future__ import annotations
from typing import Any, Dict, Tuple
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq


def aligned_strings(ref: Seq, cand: Seq) -> Tuple[str, str]:
    alr = PairwiseAligner()
    alr.mode, alr.match_score, alr.mismatch_score, alr.open_gap_score, alr.extend_gap_score = "global", 2, -1, -5, -1
    aln = next(iter(alr.align(str(ref), str(cand))))
    rp, cp = [], []
    rpos, cpos = 0, 0
    for (rs, re), (cs, ce) in zip(aln.aligned[0], aln.aligned[1]):
        if rs > rpos:
            rp.append(str(ref[rpos:rs]))
            cp.append("-" * (rs - rpos))
        if cs > cpos:
            rp.append("-" * (cs - cpos))
            cp.append(str(cand[cpos:cs]))
        rp.append(str(ref[rs:re]))
        cp.append(str(cand[cs:ce]))
        rpos, cpos = re, ce
    if rpos < len(ref):
        rp.append(str(ref[rpos:]))
        cp.append("-" * (len(ref) - rpos))
    if cpos < len(cand):
        rp.append("-" * (len(cand) - cpos))
        cp.append(str(cand[cpos:]))
    return "".join(rp), "".join(cp)


def indel_metrics(ref_aln: str, cand_aln: str) -> Dict[str, Any]:
    events = []
    i, rco = 0, 0
    while i < len(ref_aln):
        r, c = ref_aln[i], cand_aln[i]
        if r != "-":
            rco += 1
        if r == "-" or c == "-":
            typ = "ins" if r == "-" else "del"
            sr = rco
            l = 0
            while i < len(ref_aln) and ((typ == "ins" and ref_aln[i] == "-") or (typ == "del" and cand_aln[i] == "-")):
                if typ == "del" and ref_aln[i] != "-":
                    rco += 1
                l += 1
                i += 1
            events.append({"type": typ, "sr": sr, "er": rco if typ == "del" else sr, "len": l, "mod3": l % 3})
            continue
        i += 1
    ins_bp = sum(e["len"] for e in events if e["type"] == "ins")
    del_bp = sum(e["len"] for e in events if e["type"] == "del")
    off, rest = 0, 0
    smry = []
    for e in events:
        d = e["len"] if e["type"] == "ins" else -e["len"]
        b = off % 3
        off = (off + d) % 3
        if b != 0 and off == 0:
            rest += 1
        if e["type"] == "del":
            smry.append(f"del:ref_{e['sr']}-{e['er']},len={e['len']},mod3={e['mod3']}")
        else:
            smry.append(f"ins:ref_{e['sr']},len={e['len']},mod3={e['mod3']}")
    return {
        "insertion_bp_relative_to_ref": ins_bp,
        "deletion_bp_relative_to_ref": del_bp,
        "n_inframe_indel_events": sum(1 for e in events if e["mod3"] == 0),
        "n_out_of_frame_indel_events": sum(1 for e in events if e["mod3"] != 0),
        "indel_event_summary": ";".join(smry),
        "frame_offset_final": off,
        "frame_restored_after_disruption": rest > 0,
    }
