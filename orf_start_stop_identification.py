#!/usr/bin/env python3

from __future__ import annotations
from typing import Any, Dict, Optional, Tuple
from Bio.Seq import Seq

VALID_START_CODONS = {"ATG", "GTG", "TTG"}
VALID_STOP_CODONS = {"TAA", "TAG", "TGA"}


def interval_overlap(a: Tuple[int, int], b: Tuple[int, int]) -> int:
    a_s, a_e = sorted((int(a[0]), int(a[1])))
    b_s, b_e = sorted((int(b[0]), int(b[1])))
    return max(0, min(a_e, b_e) - max(a_s, b_s))


def scan_expected_frame_for_stop(seq: Seq, start_index: int) -> Optional[Tuple[int, int]]:
    t = str(seq).upper()
    if start_index < 0 or start_index + 3 > len(t) or t[start_index:start_index + 3] not in VALID_START_CODONS:
        return None
    for p in range(start_index + 3, len(t) - 2, 3):
        if t[p:p + 3] in VALID_STOP_CODONS:
            return start_index, p + 3
    return None


def scan_same_frame_start_stop_pairs(
    seq: Seq,
    frame: int,
    expected_index: int,
    selected_span: Optional[Tuple[int, int]],
) -> Optional[Tuple[int, int]]:
    t = str(seq).upper()
    cands = []
    for s in range(frame, len(t) - 2, 3):
        if t[s:s + 3] not in VALID_START_CODONS:
            continue
        for st in range(s + 3, len(t) - 2, 3):
            if t[st:st + 3] in VALID_STOP_CODONS:
                end = st + 3
                l = end - s
                ov = interval_overlap((s, end), selected_span) if selected_span else 0
                if selected_span is None or ov > 0:
                    cands.append(((-ov, abs(s - expected_index), -l, s), (s, end)))
                break
    if not cands:
        return None
    cands.sort(key=lambda x: x[0])
    return cands[0][1]


def identify_orf_start_stop(
    seq: Seq,
    expected_index: int,
    selected_span: Optional[Tuple[int, int]] = None,
) -> Dict[str, Any]:
    t = str(seq).upper()
    e_codon = t[expected_index:expected_index + 3] if 0 <= expected_index and expected_index + 3 <= len(t) else ""
    e_found = e_codon in VALID_START_CODONS

    pair = scan_expected_frame_for_stop(seq, expected_index) if e_found else None
    if pair is None:
        pair = scan_same_frame_start_stop_pairs(seq, expected_index % 3, expected_index, selected_span)

    if pair is None:
        return {"a_cds_frame_status": "absent", "start": None, "end": None, "candidate_seq": None}

    st, en = pair
    return {"a_cds_frame_status": "present", "start": st, "end": en, "candidate_seq": Seq(t[st:en])}
