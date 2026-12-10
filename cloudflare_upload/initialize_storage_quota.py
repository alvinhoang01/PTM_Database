"""Read bucket inventory and write a one-time D1 baseline initialization script.

Stop all uploads while collecting inventory and applying the SQL. This script
uses the root .env and does not change R2 objects or contact D1.
"""

import argparse
from datetime import datetime, timezone
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ptmdatabase.Back_end.storage import get_bucket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="storage-baseline.sql")
    args = parser.parse_args()
    client, bucket = get_bucket()
    total_bytes = 0
    count = 0
    for page in client.get_paginator("list_objects_v2").paginate(Bucket=bucket):
        for item in page.get("Contents", []):
            total_bytes += item["Size"]
            count += 1
    timestamp = datetime.now(timezone.utc).isoformat()
    # Previous quota reservations already count some existing objects. Retain
    # conservative reservations when they exceed the inventory (failed writes).
    sql = f"""INSERT INTO upload_storage_baseline(id, bytes, initialized_at)
SELECT 1, MAX(0, {total_bytes} - COALESCE(SUM(bytes), 0)), '{timestamp}'
FROM upload_usage WHERE 1
ON CONFLICT(id) DO NOTHING;
"""
    Path(args.output).write_text(sql, encoding="utf-8")
    print(f"Scanned {count} objects in {bucket}, totaling {total_bytes} bytes.")
    print(f"Wrote {args.output}. Apply once while uploads remain stopped.")


if __name__ == "__main__":
    main()
