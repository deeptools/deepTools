from deeptools.utilities import toBytes, toString


def test_unicode_labels():
    labels = ["H3K4me3", "β-actin", "10 µm"]
    encoded = toBytes(labels)
    assert encoded == [label.encode("utf-8") for label in labels]
    assert toString(encoded) == labels
