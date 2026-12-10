from pathlib import Path
import sqlite3
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from protection import RESERVE_QUOTA, validate_fasta


class UploadProtectionTests(unittest.TestCase):
    def test_generated_ptm_tags_and_wrapped_lines(self):
        self.assertEqual(validate_fasta(
            b">protein1\nAS[phos\npho]TK[ac,ub]N[N2H3F0S0G0]\n>protein2\nACDX*\n"
        ), 2)

    def test_invalid_files(self):
        for content in (
            b"", b"plain text", b">\nACD", b">first\n>second\nACD",
            b">first\n", b">first\nAC<script>", b">first\nAC[unknown]",
            b">first\n\xff",
        ):
            with self.subTest(content=content), self.assertRaises(ValueError):
                validate_fasta(content)

    def test_atomic_quota_boundaries_and_day_reset(self):
        schema = Path(__file__).resolve().parents[1] / "schema.sql"
        with sqlite3.connect(":memory:") as db:
            db.executescript(schema.read_text())
            db.execute("INSERT INTO upload_storage_baseline VALUES (1, 0, 'test')")
            self.assertIsNotNone(db.execute(RESERVE_QUOTA, ("2026-12-09", 6, 2, 10, 100)).fetchone())
            self.assertIsNone(db.execute(RESERVE_QUOTA, ("2026-12-09", 5, 2, 10, 100)).fetchone())
            self.assertIsNotNone(db.execute(RESERVE_QUOTA, ("2026-12-09", 4, 2, 10, 100)).fetchone())
            self.assertIsNone(db.execute(RESERVE_QUOTA, ("2026-12-09", 1, 2, 10, 100)).fetchone())
            self.assertEqual(db.execute("SELECT uploads, bytes FROM upload_usage").fetchone(), (2, 10))
            self.assertIsNotNone(db.execute(RESERVE_QUOTA, ("2026-12-10", 1, 2, 10, 100)).fetchone())

    def test_cumulative_budget_includes_existing_files_and_previous_days(self):
        schema = Path(__file__).resolve().parents[1] / "schema.sql"
        with sqlite3.connect(":memory:") as db:
            db.executescript(schema.read_text())
            args = ("2026-12-09", 1, 100, 100, 10)
            self.assertIsNone(db.execute(RESERVE_QUOTA, args).fetchone())
            db.execute("INSERT INTO upload_storage_baseline VALUES (1, 6, 'test')")
            self.assertIsNotNone(db.execute(RESERVE_QUOTA, ("2026-12-09", 3, 100, 100, 10)).fetchone())
            self.assertIsNone(db.execute(RESERVE_QUOTA, ("2026-12-10", 2, 100, 100, 10)).fetchone())
            self.assertIsNotNone(db.execute(RESERVE_QUOTA, ("2026-12-10", 1, 100, 100, 10)).fetchone())
            self.assertIsNone(db.execute(RESERVE_QUOTA, ("2026-12-11", 1, 100, 100, 10)).fetchone())


if __name__ == "__main__":
    unittest.main()
