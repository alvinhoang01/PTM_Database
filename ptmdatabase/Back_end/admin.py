from pathlib import Path
import unicodedata
from urllib.parse import quote

from botocore.exceptions import BotoCoreError, ClientError
from fastapi import APIRouter, Depends, Header, HTTPException, Query, Response
from fastapi.responses import FileResponse, StreamingResponse
from starlette.background import BackgroundTask

if __package__:
    from . import storage
    from .access import require_admin
else:
    import storage
    from access import require_admin


router = APIRouter(prefix="/admin", dependencies=[Depends(require_admin)])
PRIVATE_HEADERS = {"Cache-Control": "private, no-store", "X-Content-Type-Options": "nosniff"}


def valid_upload_key(key):
    if not key.startswith(storage.UPLOAD_PREFIX) or "\\" in key:
        return False
    parts = key[len(storage.UPLOAD_PREFIX):].split("/")
    if any(part in ("", ".", "..") for part in parts):
        return False
    return all(unicodedata.category(ch) not in {"Cc", "Cf"} for ch in key)


def checked_key(key: str = Query(..., min_length=1, max_length=1024)):
    if not valid_upload_key(key):
        raise HTTPException(400, "Invalid upload key.")
    return key


def r2_error(exc):
    if isinstance(exc, ClientError):
        code = exc.response.get("Error", {}).get("Code")
        if code in ("NoSuchKey", "NotFound", "404"):
            return HTTPException(404, "This file could not be found.")
        if code in ("InvalidArgument", "InvalidToken") and exc.operation_name == "ListObjectsV2":
            return HTTPException(400, "Invalid page cursor. Refresh the file list.")
    return HTTPException(502, "File storage is temporarily unavailable.")


@router.get("/", include_in_schema=False)
def admin_page():
    headers = {
        **PRIVATE_HEADERS,
        "Content-Security-Policy": "default-src 'none'; script-src 'self'; style-src 'unsafe-inline'; "
                                   "connect-src 'self'; frame-ancestors 'none'; base-uri 'none'",
        "Referrer-Policy": "no-referrer",
    }
    return FileResponse(Path(__file__).with_name("admin.html"), media_type="text/html", headers=headers)


@router.get("/admin.js", include_in_schema=False)
def admin_script():
    return FileResponse(Path(__file__).with_name("admin.js"), media_type="text/javascript", headers=PRIVATE_HEADERS)


@router.get("/files")
def list_files(response: Response, cursor: str = Query(default=None, max_length=4096)):
    client, bucket = storage.get_bucket()
    params = {"Bucket": bucket, "Prefix": storage.UPLOAD_PREFIX, "MaxKeys": 50}
    if cursor:
        params["ContinuationToken"] = cursor
    try:
        page = client.list_objects_v2(**params)
    except (BotoCoreError, ClientError) as exc:
        raise r2_error(exc) from exc

    response.headers.update(PRIVATE_HEADERS)
    files = [
        {
            "key": item["Key"],
            "name": item["Key"].rsplit("/", 1)[-1],
            "size": item["Size"],
            "modified": item["LastModified"].isoformat(),
        }
        for item in page.get("Contents", [])
        if valid_upload_key(item["Key"])
    ]
    return {"files": files, "next_cursor": page.get("NextContinuationToken")}


@router.get("/download")
def download_file(key: str = Depends(checked_key)):
    client, bucket = storage.get_bucket()
    try:
        obj = client.get_object(Bucket=bucket, Key=key)
    except (BotoCoreError, ClientError) as exc:
        raise r2_error(exc) from exc

    body = obj["Body"]
    name = quote(key.rsplit("/", 1)[-1], safe="")
    headers = {
        **PRIVATE_HEADERS,
        "Content-Disposition": f"attachment; filename=\"download.fasta\"; filename*=UTF-8''{name}",
        "Content-Length": str(obj["ContentLength"]),
    }
    def chunks():
        try:
            yield from body.iter_chunks(chunk_size=64 * 1024)
        finally:
            body.close()

    return StreamingResponse(chunks(), media_type="application/octet-stream",
                             headers=headers, background=BackgroundTask(body.close))


@router.delete("/files", status_code=204)
def delete_file(key: str = Depends(checked_key), x_confirm_delete: str = Header(default="")):
    # Cross-origin browser requests with this header require a CORS preflight.
    if x_confirm_delete != "yes":
        raise HTTPException(403, "Deletion requires confirmation.")
    client, bucket = storage.get_bucket()
    try:
        client.delete_object(Bucket=bucket, Key=key)
    except (BotoCoreError, ClientError) as exc:
        raise r2_error(exc) from exc
    return Response(status_code=204, headers=PRIVATE_HEADERS)
