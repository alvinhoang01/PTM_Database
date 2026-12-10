from datetime import datetime
from hmac import compare_digest
from io import TextIOWrapper
import os
from pathlib import PureWindowsPath
import re
from typing import Optional
import unicodedata
from uuid import uuid4

from boto3.exceptions import S3UploadFailedError
from botocore.exceptions import BotoCoreError, ClientError
from fastapi import FastAPI, File, Form, Header, HTTPException, UploadFile

if __package__:
    from . import storage
else:
    import storage


app = FastAPI()
VERSION = "upload-route-r2-v1"


def slug(s: str) -> str:
    s = re.sub(r"[^a-z0-9]+", "-", s.strip().lower())
    return s.strip("-") or "na"


@app.post("/upload-fasta/")
def upload_fasta(
    file: UploadFile = File(...),
    username: str = Form(...),
    filename: str = Form(...),
    organization: str = Form(...),
    lab_pi: str = Form(...),
    x_upload_token: Optional[str] = Header(None),
):
    expected = os.getenv("PTM_UPLOAD_TOKEN")
    if not expected:
        raise HTTPException(503, "Upload service is not configured.")
    if not x_upload_token or not compare_digest(x_upload_token.encode(), expected.encode()):
        raise HTTPException(401, "Invalid upload credentials.")

    if (
        not filename.strip()
        or filename in {".", ".."}
        or PureWindowsPath(filename).name != filename
        or any(unicodedata.category(ch) in {"Cc", "Cf"} for ch in filename)
    ):
        raise HTTPException(400, "Provide a filename without a path or control characters.")

    now = datetime.now()
    year, month = now.strftime("%Y"), now.strftime("%B")
    org_part = f"org={slug(organization)}"
    pi_part = f"pi={slug(lab_pi)}"
    user_part = f"user={slug(username)}"
    upload_id = uuid4().hex
    key = f"{storage.UPLOAD_PREFIX}{year}/{month}/{org_part}/{pi_part}/{user_part}/{upload_id}/{filename}"
    if len(key.encode("utf-8")) > 1024:
        raise HTTPException(400, "The filename or profile fields are too long.")

    client, bucket = storage.get_bucket()
    try:
        reader = TextIOWrapper(file.file, encoding="utf-8", errors="ignore")
        try:
            n_entries = sum(line.startswith(">") for line in reader)
        finally:
            reader.detach()
        file.file.seek(0)
        client.upload_fileobj(
            file.file, bucket, key, ExtraArgs={"ContentType": "text/plain; charset=utf-8"}
        )
    except (BotoCoreError, ClientError, S3UploadFailedError, OSError) as exc:
        raise HTTPException(503, "Unable to store the FASTA file.") from exc

    return {
        "status": "uploaded",
        "version": VERSION,
        "saved_to": key,
        "path_parts": {
            "base": storage.UPLOAD_PREFIX,
            "year": year,
            "month": month,
            "org": org_part,
            "pi": pi_part,
            "user": user_part,
            "upload_id": upload_id,
            "filename": filename,
        },
        "echo": {"username": username, "organization": organization, "lab_pi": lab_pi},
        "n_entries": n_entries,
    }
