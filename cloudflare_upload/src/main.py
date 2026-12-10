from datetime import datetime, timezone
from hmac import compare_digest
from pathlib import PureWindowsPath
import re
import unicodedata
from uuid import uuid4

from fastapi import FastAPI, File, Form, Header, HTTPException, Request, UploadFile
from starlette.formparsers import MultiPartParser
from workers import asgi
from js import Object
from pyodide.ffi import to_js

from protection import RESERVE_QUOTA, validate_fasta


app = FastAPI(title="ProteoformDB upload API")
MAX_FILE_SIZE = 20 * 1024 * 1024
# Keep accepted multipart uploads in memory in the Workers runtime.
MultiPartParser.spool_max_size = MAX_FILE_SIZE + 1024 * 1024
VERSION = "upload-route-r2-workers-v1"


class UploadBodyLimit:
    """Bound received bytes even when Content-Length is absent or incorrect."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        received = 0

        async def limited_receive():
            nonlocal received
            message = await receive()
            received += len(message.get("body", b""))
            if received > MAX_FILE_SIZE + 1024 * 1024:
                raise HTTPException(413, "Upload exceeds the 20 MiB file limit.")
            return message

        if scope["type"] == "http" and scope["method"] == "POST":
            await self.app(scope, limited_receive, send)
        else:
            await self.app(scope, receive, send)


app.add_middleware(UploadBodyLimit)


def slug(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", value.strip().lower()).strip("-") or "na"


@app.middleware("http")
async def check_upload_request(request: Request, call_next):
    # Authenticate before FastAPI parses multipart files.
    if request.url.path == "/upload-fasta/" and request.method == "POST":
        from fastapi.responses import JSONResponse

        expected = getattr(request.scope["env"], "PTM_UPLOAD_TOKEN", "")
        supplied = request.headers.get("X-Upload-Token", "")
        if not expected:
            return JSONResponse({"detail": "Upload service is not configured."}, status_code=503)
        if not supplied or not compare_digest(supplied.encode(), expected.encode()):
            return JSONResponse({"detail": "Invalid upload credentials."}, status_code=401)
        try:
            limiter = request.scope["env"].UPLOAD_RATE_LIMITER
            result = await limiter.limit(
                to_js({"key": "upload-fasta"}, dict_converter=Object.fromEntries)
            )
        except Exception:
            return JSONResponse({"detail": "Upload protection is unavailable."}, status_code=503)
        if not result.success:
            return JSONResponse(
                {"detail": "Too many upload requests. Try again in one minute."},
                status_code=429, headers={"Retry-After": "60"},
            )
        length = request.headers.get("content-length")
        if length:
            try:
                size = int(length)
            except ValueError:
                return JSONResponse({"detail": "Invalid Content-Length."}, status_code=400)
            if size > MAX_FILE_SIZE + 1024 * 1024:
                return JSONResponse({"detail": "Upload exceeds the 20 MiB file limit."}, status_code=413)
    return await call_next(request)


@app.get("/")
async def health():
    return {"status": "ok", "service": "proteoformdb-upload-api"}


@app.post("/upload-fasta/")
async def upload_fasta(
    request: Request,
    file: UploadFile = File(...),
    username: str = Form(...),
    filename: str = Form(...),
    organization: str = Form(...),
    lab_pi: str = Form(...),
    x_upload_token: str = Header(default=""),
):
    if (
        not filename.strip()
        or filename in {".", ".."}
        or PureWindowsPath(filename).name != filename
        or any(unicodedata.category(ch) in {"Cc", "Cf"} for ch in filename)
    ):
        raise HTTPException(400, "Provide a filename without a path or control characters.")

    now = datetime.now(timezone.utc)
    parts = {
        "base": "uploads/",
        "year": now.strftime("%Y"),
        "month": now.strftime("%B"),
        "org": f"org={slug(organization)}",
        "pi": f"pi={slug(lab_pi)}",
        "user": f"user={slug(username)}",
        "upload_id": uuid4().hex,
        "filename": filename,
    }
    key = parts["base"] + "/".join(
        parts[name] for name in ("year", "month", "org", "pi", "user", "upload_id", "filename")
    )
    if len(key.encode("utf-8")) > 1024:
        raise HTTPException(400, "The filename or profile fields are too long.")
    content = await file.read(MAX_FILE_SIZE + 1)
    if len(content) > MAX_FILE_SIZE:
        raise HTTPException(413, "Upload exceeds the 20 MiB file limit.")
    if not filename.lower().endswith(".fasta"):
        raise HTTPException(400, "The filename must end with .fasta.")
    try:
        n_entries = validate_fasta(content)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from None

    env = request.scope["env"]
    try:
        max_uploads = int(env.DAILY_MAX_UPLOADS)
        max_bytes = int(env.DAILY_MAX_BYTES)
        total_max_bytes = int(env.TOTAL_MAX_BYTES)
        if max_uploads < 1 or max_bytes < 1 or total_max_bytes < 1:
            raise ValueError("Quota must be positive.")
        baseline = await env.UPLOAD_QUOTA.prepare(
            "SELECT bytes FROM upload_storage_baseline WHERE id = 1"
        ).first()
        if baseline is None:
            raise HTTPException(503, "Initialize the existing bucket storage quota before uploading.")
        reservation = await env.UPLOAD_QUOTA.prepare(RESERVE_QUOTA).bind(
            now.strftime("%Y-%m-%d"), len(content), max_uploads, max_bytes, total_max_bytes
        ).first()
        if reservation is None:
            used_bytes = await env.UPLOAD_QUOTA.prepare(
                "SELECT bytes + (SELECT COALESCE(SUM(bytes), 0) FROM upload_usage) "
                "AS used_bytes FROM upload_storage_baseline WHERE id = 1"
            ).first("used_bytes")
            if used_bytes + len(content) > total_max_bytes:
                return {
                    "status": "ignored",
                    "reason": "total_storage_limit",
                    "limit_bytes": total_max_bytes,
                    "n_entries": n_entries,
                }
    except HTTPException:
        raise
    except Exception:
        raise HTTPException(503, "Upload quota is unavailable.") from None
    if reservation is None:
        raise HTTPException(429, "Daily upload quota reached. Try again after 00:00 UTC.")
    # Keep the reservation if R2 fails. Retries count again, avoiding quota bypass
    # when an R2 write succeeds but its response is lost.
    try:
        await request.scope["env"].FASTA_BUCKET.put(
            key, content, httpMetadata={"contentType": "text/plain; charset=utf-8"}
        )
    except Exception:
        raise HTTPException(503, "Unable to store the FASTA file.") from None
    return {
        "status": "uploaded",
        "version": VERSION,
        "saved_to": key,
        "path_parts": parts,
        "echo": {"username": username, "organization": organization, "lab_pi": lab_pi},
        "n_entries": n_entries,
    }


Default = asgi.entrypoint(app)
