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
