"""Unit tests for the calling logic. Run with: pytest"""

import pysam
import pytest

from rna_mhscan.annotate import build_row
from rna_mhscan.classify import classify, sa_chromosomes
from rna_mhscan.crossvalidate import cross_validate, most_frequent
from rna_mhscan.extract import keep_after_filter, max_softclip
from rna_mhscan.microhomology import (build_consensus, is_similar, longest_overlap,
                                    repeat_at_abl_start, repeat_at_bcr_end, side_consensus)
from rna_mhscan.sequences import in_breakpoint_window, matched_sequence, softclip_sequence
from rna_mhscan.utils import PipelineError, read_samplesheet


def make_read(cigar, seq, sa=None, ref_id=0, pos=100):
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "22", "LN": 10000}, {"SN": "9", "LN": 10000}]})
    r = pysam.AlignedSegment(header)
    r.query_name = "r"
    r.reference_id = ref_id
    r.reference_start = pos
    r.cigarstring = cigar
    r.query_sequence = seq
    if sa:
        r.set_tag("SA", sa)
    return r


# --- extraction filter (MIN_SOFTCLIP = 10) ---
@pytest.mark.parametrize("cigar", ["57M139608N87M2S", "8S138M", "112M65913N3M13S", "101M139608N44M1S"])
def test_filter_drops(cigar):
    assert not keep_after_filter(cigar, 10)


@pytest.mark.parametrize("cigar", ["11S135M", "10S136M", "108M38S", "19S20M103S", "9S48M62S"])
def test_filter_keeps(cigar):
    assert keep_after_filter(cigar, 10)


def test_max_softclip():
    assert max_softclip("19S20M103S") == 103
    assert max_softclip("146M") == 0


# --- classification ---
def test_classify_sides():
    assert classify(make_read("100M46S", "A" * 146), "bcr")
    assert not classify(make_read("46S100M", "A" * 146), "bcr")
    assert classify(make_read("46S100M", "A" * 146), "abl")
    assert classify(make_read("90M2I54S", "A" * 146), "bcr")   # insertion ignored


def test_sa_parsing_not_fooled_by_numbers():
    # mapQ 29 must not be read as chromosome 9
    r = make_read("100M46S", "A" * 146, sa="22,5000,+,46S100M,29,0;")
    assert sa_chromosomes(r) == ["22"]
    assert "9" not in sa_chromosomes(r)


# --- sequences ---
def test_window():
    assert in_breakpoint_window(pos1=1000, breakpoint=1100, window=30, read_length=146)
    assert not in_breakpoint_window(pos1=2000, breakpoint=1100, window=30, read_length=146)


def test_matched_and_softclip():
    r = make_read("4M2I3M5S", "AAAACCGGGTTTTT")
    assert matched_sequence(r) == "AAAAGGG"
    assert softclip_sequence(r, "bcr") == "TTTTT"
    r2 = make_read("5S9M", "TTTTTAAAACCGGG")
    assert softclip_sequence(r2, "abl") == "TTTTT"
    assert softclip_sequence(r2, "bcr") is None


# --- microhomology ---
def test_longest_overlap():
    assert longest_overlap("GGGACTA", "CTATTT") == ("CTA", 3)
    assert longest_overlap("GGGCC", "GATTT") == ("", 0)


def test_similarity_and_consensus():
    assert is_similar("ACGTACGTACGTAA", "ACGTACGT")
    assert build_consensus(["AACTA", "CCCTA", "ACCTA"], anchor="end") == "ACCTA"
    assert build_consensus(["CTAG", "CTAGGG"], anchor="start") == "CTAGGG"


def test_side_consensus_support():
    seqs = ["TTTTTTTTTTACTA", "GTTTTTTTTTTACTA", "CCCCCCCCCCGGGGG"]
    cons = side_consensus(seqs, "bcr")
    assert cons.sequence.endswith("ACTA") and cons.support == 2 and cons.n_clusters == 2


def test_adjacent_repeat():
    assert repeat_at_bcr_end("TTAGGAGG", "AGG")
    assert repeat_at_abl_start("AGGAGGTT", "AGG")
    assert not repeat_at_bcr_end("TTCAGG", "AGG")


# --- cross-validation: the AGG example ---
def test_tandem_duplication_flagged():
    # BCR ...TAGG | AGG T... ABL1 ; read ...TAGGAGGT...
    cv = cross_validate(bcr_matched=["CCCTAGG"], bcr_softclip=["AGGTCC"],
                        abl_matched=["AGGTCC"], abl_softclip=["CCCTAGG"], mh_seq="AGG")
    assert cv.shared_seq == "AGG" and cv.tandem_dup_flag


def test_true_microhomology_not_flagged():
    # BCR ...A CTA | T... ; ABL1 CTA T... ; read ...ACTATC...
    cv = cross_validate(bcr_matched=["GGACTA"], bcr_softclip=["TCGG"],
                        abl_matched=["CTATCGG"], abl_softclip=["GGA"], mh_seq="CTA")
    assert not cv.tandem_dup_flag


def test_most_frequent_deterministic():
    assert most_frequent(["B", "A", "A", "B"]) == (2, "B")   # tie -> first seen


# --- final call ---
def _call(mh_len, flag, bcr=10, abl=10):
    return {"mh_seq": "AGG"[:mh_len], "mh_length": mh_len, "bcr_adjacent_repeat": False,
            "abl1_adjacent_repeat": False, "bcr_support_reads": bcr, "abl1_support_reads": abl,
            "bcr_breakpoint": 1, "abl1_breakpoint": 1, "bcr_consensus": "", "abl1_consensus": "",
            "crossval": {"tandem_dup_flag": flag, "shared_seq": "AGG" if flag else ""}}


def test_build_row_calls():
    assert build_row("s", _call(3, False), "ok", 3, {})["mmej_call"] == "MMEJ+"
    assert build_row("s", _call(2, False), "ok", 3, {})["mmej_call"] == "MMEJ-"
    row = build_row("s", _call(3, True), "ok", 3, {})
    assert row["mmej_call"] == "MMEJ-" and row["mh_ge3"] == "no" and row["tandem_dup_flag"] == "yes"
    assert build_row("s", _call(0, False, abl=0), "ok", 3, {})["mmej_call"] == "no_call"
    assert build_row("s", None, "qc_failed", 3, {})["mmej_call"] == "no_call"


# --- samplesheet ---
def test_samplesheet(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text("sample_id,chimeric_alignment,main_alignment,bcr_breakpoint,abl1_breakpoint\n"
                 "A,x/a.cram,,23632600,133729451\n")
    smp = read_samplesheet(p)[0]
    assert smp.chimeric_alignment == tmp_path / "x/a.cram"
    assert smp.main_alignment is None and smp.bcr_breakpoint == 23632600


def test_samplesheet_missing_column(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text("sample_id,chimeric_alignment\nA,a.bam\n")
    with pytest.raises(PipelineError):
        read_samplesheet(p)
