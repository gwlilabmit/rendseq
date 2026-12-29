import pytest

from rendseq.make_wig import bowtie_to_wig


HEADER = (
    "@HD\tVN:1.6\n"
    "@SQ\tSN:toy\tLN:1000\n"
    "@RG\tID:group1\n"
    "@PG\tID:program1\n"
    "@CO\tSynthetic example\n"
)
SEQUENCE = "N" * 20
ALIGNMENTS = (
    f"read1\t0\ttoy\t10\t60\t20M\t*\t0\t0\t{SEQUENCE}\t*\tNM:i:0\tMD:Z:20\n"
    f"read2\t16\ttoy\t50\t60\t20M\t*\t0\t0\t{SEQUENCE}\t*\tNM:i:0\tMD:Z:20\n"
)


def test_sam_header_preserves_wig_output(tmp_path):
    sam = tmp_path / "toy.sam"
    sam.write_text(ALIGNMENTS)
    bowtie_to_wig(sam, str(tmp_path / "plain"))
    sam.write_text(HEADER + ALIGNMENTS)
    bowtie_to_wig(sam, str(tmp_path / "header"))

    for track in ("3f", "3r", "5f", "5r"):
        expected = (tmp_path / f"plain{track}.wig").read_bytes()
        assert (tmp_path / f"header{track}.wig").read_bytes() == expected


def test_sam_header_only_writes_no_tracks(tmp_path):
    sam = tmp_path / "toy.sam"
    sam.write_text(HEADER)
    prefix = str(tmp_path / "out")
    assert bowtie_to_wig(sam, prefix) == prefix
    assert not list(tmp_path.glob("*.wig"))


@pytest.mark.parametrize("row", ["short\t0", "@XX\tunknown", "@HDextra\tbad"])
def test_malformed_non_header_still_raises(tmp_path, row):
    sam = tmp_path / "toy.sam"
    sam.write_text(row + "\n")
    with pytest.raises(IndexError):
        bowtie_to_wig(sam, str(tmp_path / "out"))
