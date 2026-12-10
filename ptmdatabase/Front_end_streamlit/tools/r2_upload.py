"""Upload generated FASTA directly from the Streamlit server, with D1 quotas."""

from datetime import datetime, timezone
from io import BytesIO
import os
from pathlib import Path, PureWindowsPath
import re
import sys
import unicodedata
from uuid import uuid4

from boto3.exceptions import S3UploadFailedError
from botocore.exceptions import BotoCoreError, ClientError
from fastapi import HTTPException
import requests

# Streamlit adds its entrypoint directory to sys.path. Include the repository
# root so the local server and Worker share storage configuration and validation.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from cloudflare_upload.src.protection import RESERVE_QUOTA, validate_fasta
from ptmdatabase.Back_end.storage import get_bucket


RATE_QUOTA = """
INSERT INTO upload_attempts(minute, requests)
VALUES (?1, 1)
ON CONFLICT(minute) DO UPDATE SET requests = upload_attempts.requests + 1
WHERE upload_attempts.requests < 10
RETURNING requests
"""


def slug(value):
    normalized = re.sub(r"[^a-z0-9]+", "-", (value or "").strip().lower())
    return normalized.strip("-") or "na"


def d1_query(sql, params):
    account = os.getenv("CLOUDFLARE_ACCOUNT_ID", "").strip()
    database = os.getenv("D1_DATABASE_ID", "").strip()
    token = os.getenv("D1_API_TOKEN", "").strip()
    if not re.fullmatch(r"[a-fA-F0-9]{32}", account) or not re.fullmatch(
        r"[a-fA-F0-9-]{36}", database
    ) or not token:
        raise ValueError("Configure CLOUDFLARE_ACCOUNT_ID, D1_DATABASE_ID and D1_API_TOKEN.")
    try:
        response = requests.post(
            f"https://api.cloudflare.com/client/v4/accounts/{account}/d1/database/{database}/query",
            headers={"Authorization": f"Bearer {token}"},
            json={"sql": sql, "params": params},
            timeout=(10, 30), allow_redirects=False,
        )
        response.raise_for_status()
        payload = response.json()
        results = payload.get("result", [])
        if not payload.get("success") or not results or not results[0].get("success"):
            raise ValueError("D1 query failed.")
        return results[0].get("results", [])
    except (requests.RequestException, ValueError, AttributeError, TypeError):
        raise ValueError("Upload quota service is unavailable. Check D1 credentials and schema.") from None


def upload_fasta_to_r2(fasta_data, filename, username, org, lab_pi):
    if (
        PureWindowsPath(filename).name != filename
        or not filename.lower().endswith(".fasta")
        or any(unicodedata.category(ch) in {"Cc", "Cf"} for ch in filename)
    ):
        raise ValueError("Provide a .fasta filename without a path or control characters.")
    content = fasta_data.encode("utf-8")
    if len(content) > 20 * 1024 * 1024:
        raise ValueError("The generated FASTA exceeds the 20 MiB upload limit.")
    n_entries = validate_fasta(content)
    try:
        client, bucket = get_bucket()
    except HTTPException:
        raise ValueError("R2 storage is not configured or is unavailable.") from None
    now = datetime.now(timezone.utc)
    key = (
        f"uploads/{now:%Y/%B}/org={slug(org)}/pi={slug(lab_pi)}/"
        f"user={slug(username)}/{uuid4().hex}/{filename}"
    )
    if len(key.encode("utf-8")) > 1024:
        raise ValueError("The filename or profile fields are too long.")
    max_uploads = int(os.getenv("DAILY_MAX_UPLOADS", "100"))
    max_bytes = int(os.getenv("DAILY_MAX_BYTES", "1073741824"))
    total_bytes = int(os.getenv("TOTAL_MAX_BYTES", "5000000000"))
    if min(max_uploads, max_bytes, total_bytes) < 1:
        raise ValueError("Upload limits must be positive.")
    if not d1_query("SELECT bytes FROM upload_storage_baseline WHERE id = 1", []):
        raise ValueError("Initialize the existing bucket storage quota before uploading.")
    if not d1_query(RATE_QUOTA, [now.strftime("%Y-%m-%dT%H:%M")]):
        raise ValueError("Too many upload attempts. Try again in one minute.")
    reservation = d1_query(
        RESERVE_QUOTA,
        [now.strftime("%Y-%m-%d"), len(content), max_uploads, max_bytes, total_bytes],
    )
    if not reservation:
        usage = d1_query(
            "SELECT bytes + (SELECT COALESCE(SUM(bytes), 0) FROM upload_usage) "
            "AS used_bytes FROM upload_storage_baseline WHERE id = 1", [],
        )
        if usage and usage[0]["used_bytes"] + len(content) > total_bytes:
            return {"status": "ignored", "reason": "total_storage_limit"}
        raise ValueError("Daily upload quota reached. Try again after 00:00 UTC.")
    # Retain quota on failed/ambiguous writes, as the Worker does.
    try:
        client.upload_fileobj(
            BytesIO(content), bucket, key,
            ExtraArgs={"ContentType": "text/plain; charset=utf-8"},
        )
    except (BotoCoreError, ClientError, S3UploadFailedError, OSError):
        raise ValueError("Unable to store the FASTA file in R2.") from None
    return {"status": "uploaded", "saved_to": key, "n_entries": n_entries}
