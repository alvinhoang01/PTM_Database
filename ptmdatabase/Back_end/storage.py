from functools import lru_cache
import os
from pathlib import Path

import boto3
from botocore.config import Config
from botocore.exceptions import BotoCoreError, ClientError
from fastapi import HTTPException
from dotenv import load_dotenv


load_dotenv(Path(__file__).resolve().parents[2] / ".env", encoding="utf-8-sig")


UPLOAD_PREFIX = "uploads/"


@lru_cache(maxsize=1)
def get_bucket():
    """Return the configured R2 client and private bucket name."""
    endpoint = os.getenv("R2_ENDPOINT_URL")
    bucket = os.getenv("R2_BUCKET_NAME")
    access_key = os.getenv("R2_ACCESS_KEY_ID")
    secret_key = os.getenv("R2_SECRET_ACCESS_KEY")
    if not all((endpoint, bucket, access_key, secret_key)):
        raise HTTPException(503, "Object storage is not configured.")

    try:
        client = boto3.client(
            "s3",
            region_name="auto",
            endpoint_url=endpoint,
            aws_access_key_id=access_key,
            aws_secret_access_key=secret_key,
            config=Config(signature_version="s3v4", s3={"addressing_style": "path"}),
        )
    except (BotoCoreError, ClientError, ValueError) as exc:
        raise HTTPException(503, "Object storage is unavailable.") from exc

    return client, bucket
