"""Small synthetic checks and reference results. No downloads needed."""
import gzip
import json
import tempfile
import unittest
from pathlib import Path
from analyse import extract, summarize
from build_index import members


class TutorialTests(unittest.TestCase):
    def test_weighting_and_zeros(self):
        rows = summarize("Example", ["1V", "2S", "2S", "2S", None], [2, 0, 0, 0, 12])
        total = rows[0]
        self.assertEqual((total["mice"], total["nuclei"], total["detected"]), (2, 4, 1))
        self.assertEqual(total["pooled_pct"], 25)
        self.assertEqual(total["mean_mouse_pct"], 50)
        self.assertEqual(total["mean_normalized"], 0.5)
        self.assertEqual(rows[2]["detected"], 0)

    def test_gzip_and_matching(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "matrix.csv.gz"
            parts = [b'"",one,two\n', b'Sstr5,1,0\nChat,0,3\n', b'Bad,0,nan\n']
            path.write_bytes(b"".join(gzip.compress(p) for p in parts))
            self.assertEqual([s.encode() for _, s in members(path)], parts)
            ids = ["one", "two"]
            self.assertEqual(list(extract(path, ["Chat"], ids)), [("Chat", [0, 3])])
            with self.assertRaises(ValueError):
                list(extract(path, ["Chat"], ids[::-1]))
            for name in ["Missing", "Bad"]:
                with self.assertRaises(ValueError):
                    list(extract(path, [name], ids))

    def test_reference_tables(self):
        def load(name):
            text = Path(__file__).with_name(name).read_text(encoding="utf-8")
            return json.loads(text.partition(" = ")[2].strip().removesuffix(";"))
        examples = load("examples.js")
        index = load("gene_index.js")
        self.assertEqual(len(index["genes"]), 27998)
        self.assertEqual(examples["Sstr5"][0]["detected"], 147)
        self.assertEqual(examples["Sstr2"][0]["detected"], 1906)
        for gene, rows in examples.items():
            self.assertIn(gene, index["genes"])
            self.assertEqual([r["mice"] for r in rows], [20, 6, 7, 7])
            self.assertEqual(rows[0]["nuclei"], 49392)
            for key in ["nuclei", "detected"]:
                self.assertEqual(rows[0][key], sum(r[key] for r in rows[1:]))
            for row in rows:
                self.assertAlmostEqual(row["pooled_pct"], 100 * row["detected"] / row["nuclei"])
            self.assertAlmostEqual(rows[0]["mean_mouse_pct"],
                                   sum(r["mice"]*r["mean_mouse_pct"] for r in rows[1:])/20)


if __name__ == "__main__":
    unittest.main()
