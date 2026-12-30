"""Unit tests for the parts of the port that need no external tools.

The heavy validation of this package was done by running each stage against
the recorded TIGER 2.1 outputs for *Agrobacterium fabrum* C58 and diffing:
``trna.gff``, ``tmrna.raw.gff``, ``rfam.gff``, ``rfind.gff``, ``ttm.gff``,
``ttm.fa``, ``genome.dnaRA``, ``resolve3.gff``, ``prevScores.gff`` and the
final BEAV table all came out byte-identical.  Those fixtures are far too
large to ship here, so what follows pins the pure-Python logic: the number
formatting the GFFs depend on, the scoring formulas, the interval algebra
that replaces bedtools, and the text manipulations the bash loop used to do.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from tigerpy import intervals, merge, report, resolve, seqio, stats, typing_stage


# --------------------------------------------------------------------------
# number formatting
# --------------------------------------------------------------------------

@pytest.mark.parametrize("value,expected", [
    (0.000273595840276885, "0.000273595840276885"),
    (-3.27046068596846, "-3.27046068596846"),
    (1.33351607121781, "1.33351607121781"),
    (-0.000249999999999972, "-0.000249999999999972"),
    (30232, "30232"),
    (30232.0, "30232"),
    (0.0, "0"),
    ("L", "L"),
    (None, ""),
])
def test_perl_num_matches_perl_stringification(value, expected):
    assert resolve.perl_num(value) == expected


def test_perl_num_keeps_fifteen_significant_digits():
    # Python's repr would give 0.00027359584027688503 here.
    assert resolve.perl_num(0.00027359584027688503) == "0.000273595840276885"


# --------------------------------------------------------------------------
# scoring
# --------------------------------------------------------------------------

def test_resolve_score_reproduces_a_recorded_call():
    """The contig_1 30 kb island, as prevScores.gff records it."""
    overall, logscore = resolve.score(
        30232, 3121, 1.33351607121781, 9.08359759968869,
        0.559056649647459, -0.000249999999999972, 0.000637500000000044)
    assert resolve.perl_num(overall) == "0.000273595840276885"
    assert resolve.perl_num(logscore) == "-3.27046068596846"


def test_resolve_logscore_is_relative_to_the_cutoff():
    overall, logscore = resolve.score(10000, 100, 0.0, 0.0, 0.0, 0.1, 0.01)
    assert logscore == pytest.approx(
        math.log10(overall) - math.log10(resolve.CUTOFF))


def test_a_longer_island_scores_as_less_likely_to_be_a_false_positive():
    short, _ = resolve.score(2000, 100, 0.0, 0.0, 0.0, 0.05, 0.01)
    long_, _ = resolve.score(200000, 100, 0.0, 0.0, 0.0, 0.05, 0.01)
    assert long_ < short


def test_comparative_scores_are_between_zero_and_one():
    islr, comp = merge.comparative_scores(
        30232, 3104, 0.885453955341795, 9.00109649294628,
        0.5459775924521943, -0.01915, 0.0576250000000000)
    for value in (islr, comp):
        assert 0.0 < value < 1.0


# --------------------------------------------------------------------------
# composition statistics
# --------------------------------------------------------------------------

def test_relative_abundances_of_a_uniform_sequence_are_near_one():
    ra = stats.rel_abun("ACGT" * 250)
    assert ra[0] == pytest.approx(1.0, abs=0.01)


def test_composition_bias_of_a_sequence_against_itself_is_zero():
    seq = "ACGTTGCAAGGCCTTAACGT" * 50
    reference = stats.rel_abun(seq)
    delta_gc, dinuc = stats.composition_bias(seq, reference)
    assert delta_gc == 0.0
    assert dinuc == 0.0


def test_composition_bias_notices_a_skewed_sequence():
    reference = stats.rel_abun("ACGT" * 500)
    _, dinuc = stats.composition_bias("AAAACCCCGGGGTTTT" * 125, reference)
    assert dinuc > 0.0


def test_rel_abun_rounds_to_four_decimals_like_relabun_pl():
    for value in stats.rel_abun("ACGTTGCAAGGCCTTAACGT" * 20):
        assert round(value, 4) == value


# --------------------------------------------------------------------------
# intervals (the bedtools replacement)
# --------------------------------------------------------------------------

def test_overlap_length_is_zero_for_disjoint_intervals():
    assert intervals.overlap_length(1, 10, 20, 30) == 0


def test_overlap_length_counts_the_shared_bases_inclusively():
    assert intervals.overlap_length(1, 10, 6, 30) == 5


def test_passes_fraction_implements_bedtools_f():
    # 5 of A's 10 bases are covered: passes -f 0.5, fails -f 0.9
    assert intervals.passes_fraction(1, 10, 6, 30, f=0.5)
    assert not intervals.passes_fraction(1, 10, 6, 30, f=0.9)


# --------------------------------------------------------------------------
# GFF IO
# --------------------------------------------------------------------------

def test_attribute_round_trip():
    text = "ID=x;len=100;note=;"
    attrs = seqio.parse_attributes(text)
    assert attrs["ID"] == "x"
    assert attrs["len"] == "100"


def test_gff_coordinates_drop_partial_markers(tmp_path: Path):
    path = tmp_path / "a.gff"
    path.write_text("c1\tsrc\tCDS\t<1\t>99\t.\t+\t0\tID=g1;\n")
    feature = next(iter(seqio.read_gff(path)))
    assert (feature.start, feature.end) == (1, 99)


def test_revcomp():
    assert seqio.revcomp("AACGT") == "ACGTT"


# --------------------------------------------------------------------------
# resolve: integrase lookup
# --------------------------------------------------------------------------

def test_parse_attrs_skips_empty_values_like_resolve_pl():
    attrs = resolve.parse_attrs("ID=a;questionable=;len=5;")
    assert "questionable" not in attrs
    assert attrs == {"ID": "a", "len": "5"}


def test_read_file_tolerates_a_missing_file(tmp_path: Path):
    assert resolve.read_file(tmp_path / "nope.txt") == []


def test_read_file_drops_comments(tmp_path: Path):
    path = tmp_path / "x.txt"
    path.write_text("#header\na\tb\n")
    assert resolve.read_file(path) == ["a\tb"]


# --------------------------------------------------------------------------
# typing
# --------------------------------------------------------------------------

def _gene(pfam: str = "", product: str = "", ident: str = "g") -> typing_stage.Gene:
    return typing_stage.Gene(ident=ident, dna="c1", left=1, right=10, strand="+",
                             product=product,
                             pfams=[(pfam, 100.0)] if pfam else [])


def test_ice_call_needs_seven_ice_families_or_fifteen_percent():
    families = {"MobA_MobL", "VirB8", "TrbL"}
    members = [_gene("VirB8") for _ in range(7)] + \
              [_gene(product="hypothetical protein") for _ in range(50)]
    assert typing_stage.ice_call(members, families, 50000)["call"] == 1


def test_ice_call_is_zero_without_ice_genes():
    members = [_gene("ABC_tran") for _ in range(20)]
    assert typing_stage.ice_call(members, {"VirB8"}, 50000)["call"] == 0


def test_ice_call_survives_an_island_with_no_genes():
    assert typing_stage.ice_call([], {"VirB8"}, 5000)["call"] == 0


def test_phage_call_needs_structural_and_functional_for_one():
    out = typing_stage.phage_call(
        [_gene("Phage_tail_X"), _gene("Terminase_GpA")],
        {"Phage_tail_X"}, {"Terminase_GpA"}, 30000)
    assert out["call"] == 1


def test_phage_call_flags_a_short_zot_element_as_filamentous():
    out = typing_stage.phage_call(
        [_gene("Phage_tail_X"), _gene("Zot")],
        {"Phage_tail_X"}, {"Zot"}, 9000)
    assert out["call"] == 4


def test_zot_in_a_long_element_is_not_filamentous():
    out = typing_stage.phage_call(
        [_gene("Phage_tail_X"), _gene("Zot")],
        {"Phage_tail_X"}, {"Zot"}, 30000)
    assert out["call"] == 1


@pytest.mark.parametrize("phage,ice,expected", [
    (1, 1, "PhageICE"), (1, 2, "PhageICE"), (2, 1, "ICE1"), (3, 2, "ICE2"),
    (4, 0, "PhageFil"), (1, 0, "Phage1"), (2, 0, "Phage2"), (0, 1, "ICE1"),
    (0, 2, "ICE2"), (0, 0, "other"),
])
def test_element_type_table(phage, ice, expected):
    assert typing_stage.element_type(phage, ice) == expected


def test_sanitise_id_matches_gff2fa():
    assert typing_stage.sanitise_id("agroC58.30.G") == "agroC58.30.G"
    assert typing_stage.sanitise_id("Abc.3.A,B") == "Abc.3.AxB"
    assert typing_stage.sanitise_id("x.1.(Y)") == "x.1.xYx"


# --------------------------------------------------------------------------
# final table
# --------------------------------------------------------------------------

def test_tandem_is_no_for_a_single_call():
    assert report._tandem("1,1") == "no"


def test_tandem_reports_count_and_position():
    assert report._tandem("3,2") == "count=3,pos=2"


def test_crossover_is_the_lower_case_part_of_a_flank():
    assert report._lowercase_only("AACTgatcGGT") == "gatc"


def test_attribute_lookup_takes_the_last_match_like_the_sed():
    attrs = "ID=a;int_site_type=a_site;type=ICE1;"
    assert report._attr(attrs, ";type") == "ICE1"


def test_table_row_layout(tmp_path: Path):
    work = tmp_path / "TIGER2"
    work.mkdir()
    (work / "resolve3.gff").write_text(
        "c1\tIslander\tisland\t100\t5100\t1.000\t+\t0\t"
        "ID=X.5.G;target=G;coord=c1/100-5100;compose=simple;"
        "ints=Y-Int.1:200-900;tnps=;deltaside=L;len=5001;deltaint=100;"
        "tandem=1,1\n")
    (work / "islesFinal.gff").write_text(
        "c1\tIslander\tisland\t100\t5100\t1.000\t+\t0\tID=X.5.G;type=ICE1;\n")
    annot = tmp_path / "a.gff3"
    annot.write_text("c1\tbakta\tCDS\t200\t900\t.\t+\t0\tlocus_tag=TAG_1;\n")
    out = report.write_table(work, annot, tmp_path / "t.out")
    row = out.read_text().rstrip("\n")
    assert row.startswith("c1")
    # the bash strips the trailing variant digit, so ICE1 is reported as ICE
    assert "ICE;target=tRNA_Gly;" in row
    assert "integrase=Y-Int:TAG_1;" in row
    assert row.endswith("tandem=no;pred_model=Islander")


def test_table_adds_att_sites_for_comparative_calls(tmp_path: Path):
    work = tmp_path / "TIGER2"
    work.mkdir()
    (work / "resolve3.gff").write_text(
        "c1\tTIGER\tisland\t100\t5100\t1.000\t+\t100.00\t"
        "ID=X.5.G;target=G;coord=c1/100-5100;compose=simple;"
        "isleLseq=AAAgatcTTT;unintSeq=CCCgatcGGG;isleRseq=TTTgatcAAA;"
        "ints=;tnps=;deltaside=L;len=5001;deltaint=100;tandem=1,1\n")
    (work / "islesFinal.gff").write_text(
        "c1\tTIGER\tisland\t100\t5100\t1.000\t+\t100.00\tID=X.5.G;type=other;\n")
    annot = tmp_path / "a.gff3"
    annot.write_text("")
    out = report.write_table(work, annot, tmp_path / "t.out", tabs=True)
    row = out.read_text().rstrip("\n")
    # "other" is reported to BEAV as an IME
    assert row.split("\t")[3].startswith("IME;")
    assert "attL=gatc;attR=gatc;attB=gatc;" in row
