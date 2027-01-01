# from unittest import TestCase

import gzip
import hashlib
import json
import os
import tempfile
import types
import warnings

import numpy as np

import deeptools.computeMatrixOperations as cmo

__author__ = 'Devon'


def getHeader(fp):
    s = fp.readline()
    if isinstance(s, bytes):
        s = s.decode()
    s = s[1:]
    return json.loads(s)


class TestComputeMatrixOperations:
    root = os.path.dirname(os.path.abspath(__file__)) + "/test_data/"
    matrix = root + "computeMatrixOperations.mat.gz"
    bed = root + "computeMatrixOperations.bed"
    rbindMatrix1 = root + "somegenes.txt.gz"
    rbindMatrix2 = root + "othergenes.txt.gz"

    def testSubset(self):
        """
        computeMatrixOperations subset
        """

        dCorrect = {"verbose": True, "scale": 1, "skip zeros": False, "nan after end": False, "sort using": "mean", "unscaled 5 prime": [0, 0, 0, 0], "body": [1000, 1000, 1000, 1000], "sample_labels": ["SRR648667.forward", "SRR648668.forward", "SRR648669.forward", "SRR648670.forward"], "downstream": [0, 0, 0, 0], "unscaled 3 prime": [0, 0, 0, 0], "group_labels": ["genes"], "bin size": [10, 10, 10, 10], "upstream": [0, 0, 0, 0], "group_boundaries": [0, 196], "sample_boundaries": [0, 100, 200, 300, 400], "max threshold": None, "ref point": [None, None, None, None], "min threshold": None, "sort regions": "no", "proc number": 20, "bin avg type": "mean", "missing data as zero": False}
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        args = f"subset -m {self.matrix} --sample SRR648667.forward SRR648668.forward SRR648669.forward SRR648670.forward -o {oname}"
        args = args.split()
        cmo.main(args)
        f = gzip.GzipFile(oname)
        d = getHeader(f)  # Skip the header, which can be in a different order
        h = hashlib.md5(f.read()).hexdigest()
        f.close()
        assert d == dCorrect
        expectedh = 'edb3c8506c3f27ebb8c7ddf94d5ba594'
        assert f'{h}' == f'{expectedh}'
        os.remove(oname)

    def testSubsetDifferentWidths(self):
        """
        computeMatrixOperations subset with samples of different width
        """
        header = {"upstream": [0, 0], "downstream": [0, 0], "body": [20, 30], "bin size": [10, 10], "ref point": [None, None], "unscaled 5 prime": [0, 0], "unscaled 3 prime": [0, 0], "sample_labels": ["A", "C"], "group_labels": ["genes"], "sample_boundaries": [0, 2, 5], "group_boundaries": [0, 1]}
        _, matrix = tempfile.mkstemp(suffix=".mat.gz")
        with gzip.open(matrix, "wt") as f:
            f.write(f"@{json.dumps(header)}\nchr1\t0\t30\tr1\t.\t+\t1\t2\t3\t4\t5\n")
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        for samples, boundaries, body, values in [
            (["C"], [0, 3], [30], [3, 4, 5]),
            (["C", "A"], [0, 3, 5], [30, 20], [3, 4, 5, 1, 2]),
        ]:
            cmo.main(["subset", "-m", matrix, "-o", oname, "--samples", *samples])
            with gzip.open(oname, "rt") as f:
                d = getHeader(f)
                row = f.readline().split("\t")
            assert d["sample_labels"] == samples
            assert d["sample_boundaries"] == boundaries
            assert d["body"] == body
            assert [float(x) for x in row[6:]] == values
        for fname in (matrix, oname):
            os.remove(fname)

    def testRelabel(self):
        """
        computeMatrixOperations relabel
        """
        dCorrect = {"verbose": True, "scale": 1, "skip zeros": False, "nan after end": False, "sort using": "mean", "unscaled 5 prime": [0, 0, 0, 0, 0, 0, 0, 0], "body": [1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000], "sample_labels": ["first", "sec ond", "3rd", "4th", "5th", "6th", "7th", "8th"], "downstream": [0, 0, 0, 0, 0, 0, 0, 0], "unscaled 3 prime": [0, 0, 0, 0, 0, 0, 0, 0], "group_labels": ["foo bar"], "bin size": [10, 10, 10, 10, 10, 10, 10, 10], "upstream": [0, 0, 0, 0, 0, 0, 0, 0], "group_boundaries": [0, 196], "sample_boundaries": [0, 100, 200, 300, 400, 500, 600, 700, 800], "max threshold": None, "ref point": [None, None, None, None, None, None, None, None], "min threshold": None, "sort regions": "no", "proc number": 20, "bin avg type": "mean", "missing data as zero": False}
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        args = f"relabel -m {self.matrix} -o {oname} --sampleLabels first sec_ond 3rd 4th 5th 6th 7th 8th --groupLabels foo_bar"
        args = args.split()
        args[7] = 'sec ond'  # split mucks up spaces
        args[-1] = 'foo bar'
        cmo.main(args)
        f = gzip.GzipFile(oname)
        d = getHeader(f)
        assert d == dCorrect
        f.close()
        os.remove(oname)

    def testfilterStrand(self):
        """
        computeMatrixOperations filterStrand
        """
        dCorrect = {"verbose": True, "scale": 1, "skip zeros": False, "nan after end": False, "sort using": "mean", "unscaled 5 prime": [0, 0, 0, 0, 0, 0, 0, 0], "body": [1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000], "sample_labels": ["SRR648667.forward", "SRR648668.forward", "SRR648669.forward", "SRR648670.forward", "SRR648667.reverse", "SRR648668.reverse", "SRR648669.reverse", "SRR648670.reverse"], "downstream": [0, 0, 0, 0, 0, 0, 0, 0], "unscaled 3 prime": [0, 0, 0, 0, 0, 0, 0, 0], "group_labels": ["genes"], "bin size": [10, 10, 10, 10, 10, 10, 10, 10], "upstream": [0, 0, 0, 0, 0, 0, 0, 0], "group_boundaries": [0, 107], "sample_boundaries": [0, 100, 200, 300, 400, 500, 600, 700, 800], "max threshold": None, "ref point": [None, None, None, None, None, None, None, None], "min threshold": None, "sort regions": "no", "proc number": 20, "bin avg type": "mean", "missing data as zero": False}
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        args = f"filterStrand -m {self.matrix} -o {oname} --strand +"
        args = args.split(' ')
        cmo.main(args)
        f = gzip.GzipFile(oname)
        d = getHeader(f)  # Skip the header, which can be in a different order
        h = hashlib.md5(f.read()).hexdigest()
        f.close()
        assert d == dCorrect
        expectedh = '300f8000be5b5f51e803b57ef08f1c9e'
        assert f'{h}' == f'{expectedh}'
        os.remove(oname)

        dCorrect = {'verbose': True, 'scale': 1, 'skip zeros': False, 'nan after end': False, 'sort using': 'mean', 'unscaled 5 prime': [0, 0, 0, 0, 0, 0, 0, 0], 'body': [1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000], 'sample_labels': ['SRR648667.forward', 'SRR648668.forward', 'SRR648669.forward', 'SRR648670.forward', 'SRR648667.reverse', 'SRR648668.reverse', 'SRR648669.reverse', 'SRR648670.reverse'], 'downstream': [0, 0, 0, 0, 0, 0, 0, 0], 'unscaled 3 prime': [0, 0, 0, 0, 0, 0, 0, 0], 'group_labels': ['genes'], 'bin size': [10, 10, 10, 10, 10, 10, 10, 10], 'upstream': [0, 0, 0, 0, 0, 0, 0, 0], 'group_boundaries': [0, 89], 'sample_boundaries': [0, 100, 200, 300, 400, 500, 600, 700, 800], 'missing data as zero': False, 'ref point': [None, None, None, None, None, None, None, None], 'min threshold': None, 'sort regions': 'no', 'proc number': 20, 'bin avg type': 'mean', 'max threshold': None}
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        args = f"filterStrand -m {self.matrix} -o {oname} --strand -"
        args = args.split()
        cmo.main(args)
        f = gzip.GzipFile(oname)
        d = getHeader(f)  # Skip the header, which can be in a different order
        h = hashlib.md5(f.read()).hexdigest()
        f.close()
        assert d == dCorrect
        expectedh = '0a6ca070a5ba4564f1ab950ac3b7c8f1'
        assert f'{h}' == f'{expectedh}'
        os.remove(oname)

    def testrbind(self):
        """
        computeMatrixOperations rbind
        """
        dCorrect = {"verbose": True, "scale": 1, "skip zeros": False, "nan after end": False, "sort using": "mean", "unscaled 5 prime": [0, 0, 0, 0, 0, 0, 0, 0], "body": [1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000], "sample_labels": ["SRR648667.forward", "SRR648668.forward", "SRR648669.forward", "SRR648670.forward", "SRR648667.reverse", "SRR648668.reverse", "SRR648669.reverse", "SRR648670.reverse"], "downstream": [0, 0, 0, 0, 0, 0, 0, 0], "unscaled 3 prime": [0, 0, 0, 0, 0, 0, 0, 0], "group_labels": ["genes"], "bin size": [10, 10, 10, 10, 10, 10, 10, 10], "upstream": [0, 0, 0, 0, 0, 0, 0, 0], "group_boundaries": [0, 392], "sample_boundaries": [0, 100, 200, 300, 400, 500, 600, 700, 800], "max threshold": None, "ref point": [None, None, None, None, None, None, None, None], "min threshold": None, "sort regions": "no", "proc number": 20, "bin avg type": "mean", "missing data as zero": False}
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        args = f"rbind -m {self.matrix} {self.matrix} -o {oname}"
        args = args.split()
        cmo.main(args)
        f = gzip.GzipFile(oname)
        d = getHeader(f)  # Skip the header, which can be in a different order
        h = hashlib.md5(f.read()).hexdigest()
        f.close()
        assert d == dCorrect
        expectedh = '3dd96c7b05e0ca5ada21212defe57fba'
        assert f'{h}' == f'{expectedh}'
        os.remove(oname)

    def testrbind2(self):
        """
        computeMatrixOperations rbind with different groups
        """
        dCorrect = {"verbose": False, "scale": 1, "skip zeros": False, "nan after end": False, "sort using": "mean", "unscaled 5 prime": [0], "body": [2], "sample_labels": ["signal"], "downstream": [1], "unscaled 3 prime": [0], "group_labels": ["somegenes", "othergenes"], "bin size": [1], "upstream": [1], "group_boundaries": [0, 3, 7], "sample_boundaries": [0, 4], "max threshold": None, "ref point": [None], "min threshold": None, "sort regions": "keep", "proc number": 1, "bin avg type": "mean", "missing data as zero": True}
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        args = f"rbind -m {self.rbindMatrix1} {self.rbindMatrix2} -o {oname}"
        args = args.split()
        cmo.main(args)
        f = gzip.GzipFile(oname)
        d = getHeader(f)  # Skip the header, which can be in a different order
        h = hashlib.md5(f.read()).hexdigest()
        f.close()
        assert d == dCorrect
        expectedh = '5d8b1517fc4c63d000b6b37f70ee163b'
        assert f'{h}' == f'{expectedh}'
        os.remove(oname)

    def testcbind(self):
        """
        computeMatrixOperations cbind
        """
        dCorrect = {"verbose": True, "scale": 1, "skip zeros": False, "nan after end": False, "sort using": "mean", "unscaled 5 prime": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], "body": [1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000], "sample_labels": ["SRR648667.forward", "SRR648668.forward", "SRR648669.forward", "SRR648670.forward", "SRR648667.reverse", "SRR648668.reverse", "SRR648669.reverse", "SRR648670.reverse", "SRR648667.forward", "SRR648668.forward", "SRR648669.forward", "SRR648670.forward", "SRR648667.reverse", "SRR648668.reverse", "SRR648669.reverse", "SRR648670.reverse"], "downstream": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], "unscaled 3 prime": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], "group_labels": ["genes"], "bin size": [10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10], "upstream": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], "group_boundaries": [0, 196], "sample_boundaries": [0, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600], "max threshold": None, "ref point": [None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None], "min threshold": None, "sort regions": "no", "proc number": 20, "bin avg type": "mean", "missing data as zero": False}
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        args = f"cbind -m {self.matrix} {self.matrix} -o {oname}"
        args = args.split()
        cmo.main(args)
        f = gzip.GzipFile(oname)
        d = getHeader(f)  # Skip the header, which can be in a different order
        h = hashlib.md5(f.read()).hexdigest()
        f.close()
        assert d == dCorrect
        expectedh = 'e55d89704bb16a11f366663a8fd90a47'
        assert f'{h}' == f'{expectedh}'
        os.remove(oname)

    def testFilterHeatmapValues(self):
        matrix = types.SimpleNamespace(
            matrix=np.array([
                [1.0, 2.0],
                [np.nan, np.nan],
                [50.0, 60.0],
            ]),
            group_boundaries=[0, 3],
            regions=["a", "b", "c"],
        )
        hm = types.SimpleNamespace(matrix=matrix)

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            cmo.filterHeatmapValues(hm, 0, 10)

        assert hm.matrix.regions == ["a", "b"]
        assert hm.matrix.group_boundaries == [0, 2]
        assert hm.matrix.matrix.tolist()[0] == [1.0, 2.0]
        assert np.isnan(hm.matrix.matrix.tolist()[1]).all()

    def testsort(self):
        """
        computeMatrixOperations sort
        """
        dCorrect = {"verbose": True, "scale": 1, "skip zeros": False, "nan after end": False, "sort using": "mean", "unscaled 5 prime": [0, 0, 0, 0, 0, 0, 0, 0], "body": [1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000], "sample_labels": ["SRR648667.forward", "SRR648668.forward", "SRR648669.forward", "SRR648670.forward", "SRR648667.reverse", "SRR648668.reverse", "SRR648669.reverse", "SRR648670.reverse"], "downstream": [0, 0, 0, 0, 0, 0, 0, 0], "unscaled 3 prime": [0, 0, 0, 0, 0, 0, 0, 0], "group_labels": ["genes"], "bin size": [10, 10, 10, 10, 10, 10, 10, 10], "upstream": [0, 0, 0, 0, 0, 0, 0, 0], "group_boundaries": [0, 196], "sample_boundaries": [0, 100, 200, 300, 400, 500, 600, 700, 800], "max threshold": None, "ref point": [None, None, None, None, None, None, None, None], "min threshold": None, "sort regions": "no", "proc number": 20, "bin avg type": "mean", "missing data as zero": False}
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        args = f"sort -m {self.matrix} -o {oname} -R {self.bed}"
        args = args.split()
        cmo.main(args)
        f = gzip.GzipFile(oname)
        d = getHeader(f)  # Skip the header, which can be in a different order
        h = hashlib.md5(f.read()).hexdigest()
        f.close()
        assert d == dCorrect
        expectedh = '10ea07d1aa58f44625abe2142ef76094'
        assert f'{h}' == f'{expectedh}'
        os.remove(oname)

    def testsortOmittedGroup(self):
        """
        computeMatrixOperations sort with a region file lacking the first group
        """
        _, merged = tempfile.mkstemp(suffix=".mat.gz")
        cmo.main(f"rbind -m {self.rbindMatrix1} {self.rbindMatrix2} -o {merged}".split())
        _, bed = tempfile.mkstemp(suffix=".bed")
        with open(bed, "w") as fh:
            fh.write("chr1\t5\t6\tgene5\t.\t.\nchr1\t4\t5\tgene4\t.\t.\n#othergenes\n")
        _, oname = tempfile.mkstemp(suffix=".mat.gz")
        cmo.main(f"sort -m {merged} -o {oname} -R {bed}".split())
        with gzip.open(oname, "rt") as f:
            d = json.loads(f.readline()[1:])
            rows = [line.split("\t") for line in f]
        assert d["group_labels"] == ["othergenes"]
        assert d["group_boundaries"] == [0, 2]
        assert [r[3] for r in rows] == ["gene5", "gene4"]
        assert [float(x) for r in rows for x in r[6:]] == [2.0] * 8
        for fname in (merged, bed, oname):
            os.remove(fname)
