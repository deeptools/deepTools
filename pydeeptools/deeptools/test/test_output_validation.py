from deeptools.parserCommon import writableFile


def test_validation_preserves_existing_output(tmp_path):
    output = tmp_path / "counts.tsv"
    output.write_text("previous results")
    assert writableFile(str(output)) == str(output)
    assert output.read_text() == "previous results"


def test_validation_leaves_no_new_file(tmp_path):
    output = tmp_path / "new.tsv"
    assert writableFile(str(output)) == str(output)
    assert not output.exists()


def test_validation_preserves_output_symlink(tmp_path):
    output = tmp_path / "output.tsv"
    target = tmp_path / "counts.tsv"
    output.symlink_to(target.name)
    assert writableFile(str(output)) == str(output)
    assert output.is_symlink()
    assert not target.exists()

    target.write_text("previous results")
    assert writableFile(str(output)) == str(output)
    assert output.read_text() == "previous results"


def test_missing_intermediate_directory(tmp_path):
    import argparse
    from unittest import TestCase

    output = tmp_path / "output.tsv"
    output.symlink_to("missing/../counts.tsv")
    with TestCase().assertRaises(argparse.ArgumentTypeError):
        writableFile(str(output))
    assert output.is_symlink()


def test_new_output_is_not_created_during_validation(tmp_path):
    import os
    from unittest.mock import patch

    output = tmp_path / "counts.tsv"
    with patch("os.open", wraps=os.open) as probe:
        assert writableFile(str(output)) == str(output)
    for call in probe.call_args_list:
        assert not (call.args[1] & os.O_CREAT)


def test_compute_matrix_rejects_output_aliases(tmp_path):
    from unittest import TestCase
    from deeptools.computeMatrix2 import process_args

    matrix = tmp_path / "matrix.gz"
    regions = tmp_path / "regions.bed"
    regions.symlink_to(matrix.name)
    scores = tmp_path / "scores.bw"
    scores.touch()
    bed = tmp_path / "input.bed"
    bed.touch()
    args = ["reference-point", "-S", str(scores), "-R", str(bed),
            "-o", str(matrix), "--outFileSortedRegions", str(regions)]
    process_args(args[:-2])
    for existing in (False, True):
        if existing:
            matrix.write_text("previous")
        with TestCase().assertRaises(SystemExit) as error:
            process_args(args)
        assert error.exception.code == 2
    assert matrix.read_text() == "previous"
    assert regions.is_symlink()


def test_validation_probes_for_overwrite_without_truncating(tmp_path):
    import os
    from unittest.mock import patch

    output = tmp_path / "matrix.gz"
    output.write_text("previous")
    with patch("os.open", wraps=os.open) as probe:
        writableFile(str(output))
    probe.assert_called_once_with(str(output), os.O_WRONLY)
    assert output.read_text() == "previous"
