import os
import re
from functools import lru_cache
from typing import Optional

import jwt
from fastapi import Header, HTTPException


@lru_cache(maxsize=1)
def _jwks_client(issuer: str) -> jwt.PyJWKClient:
    return jwt.PyJWKClient(f"{issuer}/cdn-cgi/access/certs", timeout=5)


def require_admin(
    assertion: Optional[str] = Header(default=None, alias="Cf-Access-Jwt-Assertion"),
) -> str:
    email = os.environ.get("PTM_ADMIN_EMAIL", "").strip().lower()
    audience = os.environ.get("CF_ACCESS_AUD", "").strip()
    team = os.environ.get("CF_ACCESS_TEAM_DOMAIN", "").strip().rstrip("/")
    team = team.removeprefix("https://").lower()
    if not email or not audience or not re.fullmatch(r"[a-z0-9-]+\.cloudflareaccess\.com", team):
        raise HTTPException(503, "Administrator access is not configured.")
    if not assertion:
        raise HTTPException(401, "Sign in with Cloudflare Access.")

    issuer = f"https://{team}"
    try:
        key = _jwks_client(issuer).get_signing_key_from_jwt(assertion)
        claims = jwt.decode(
            assertion,
            key.key,
            algorithms=["RS256"],
            issuer=issuer,
            audience=audience,
            options={"require": ["exp", "iss", "aud", "email"]},
        )
    except jwt.exceptions.PyJWKClientConnectionError:
        raise HTTPException(503, "Identity verification is temporarily unavailable.") from None
    except jwt.PyJWTError:
        raise HTTPException(401, "Cloudflare Access session is invalid or expired.") from None

    verified_email = claims["email"]
    if not isinstance(verified_email, str) or verified_email.lower() != email:
        raise HTTPException(403, "Administrator access is required.")
    return email
