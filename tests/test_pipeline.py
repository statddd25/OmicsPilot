import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import zipfile
from pipeline import archive, defaults, example, execute, normalize, prepare, EX


class PipelineTest(unittest.TestCase):
    def test_bad_headers(self):
        with self.assertRaises(ValueError):
            normalize(b"id,a,a\nX,1,1", "x.csv")
        self.assertEqual(normalize(b"id,a,b\nX,1,2", "x.csv"), b"id\ta\tb\nX\t1\t2\n")

    def test_mismatch(self):
        with TemporaryDirectory() as tmp:
            b = example()
            b["M"] = b["M"].replace(b"S000", b"X000")
            with self.assertRaises(ValueError):
                prepare(Path(tmp), b, defaults())

    def test_counts(self):
        with TemporaryDirectory() as tmp:
            b = example()
            b["G"] = (EX / "counts.tsv").read_bytes()
            opt = dict(defaults(), counts=True, ml=False, immune=False)
            r = Path(tmp)
            _, art, t, _ = execute(r, b, opt)
            self.assertIn("G", art)
            self.assertIn("gsea", art)
            self.assertGreater(len(t["G"]), 0)
            self.assertNotIn("immune", art)
            with zipfile.ZipFile(io.BytesIO(archive(r, art))) as z:
                self.assertIsNone(z.testzip())
                self.assertIn("plan.json", z.namelist())
                self.assertIn("report.md", z.namelist())

    def test_resume_empty(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            opt = dict(defaults(), ml=False, fc=20, gsea=False, immune=False)
            _, art, t, _ = execute(root, example(), opt)
            self.assertFalse(t["G"].selected.any())
            self.assertIn("links", art)
            self.assertNotIn("ora", art)
            self.assertEqual(
                len((art["links"] / "hits.tsv").read_text().splitlines()), 1
            )
            _, second, _, _ = execute(root, example(), opt)
            self.assertEqual(art, second)
            (art["links"] / "hits.tsv").unlink()
            _, third, _, _ = execute(root, example(), opt)
            self.assertNotEqual(art["links"], third["links"])
            self.assertEqual(art["G"], third["G"])


class RTest(unittest.TestCase):
    def test_limma_upload(self):
        import shutil
        import subprocess

        if not shutil.which("Rscript") or subprocess.call(
            ["Rscript", "-e", 'quit(status=!requireNamespace("limma",quietly=TRUE))']
        ):
            self.skipTest("requires limma")
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            opt = dict(
                defaults(), demo=False, limma=True, backend="r", ml=False, immune=False
            )
            _, art, tables, notes = execute(root, example(), opt)
            self.assertTrue(
                {"limmaG", "limmaM", "gsea", "ora", "links"} <= art.keys(), notes
            )
            self.assertIn("limma", (root / "report.md").read_text())
            self.assertGreater(tables["G"].selected.sum(), 0)
