"""Run from the project root with backend dependencies and httpx installed:

python -m unittest discover -s tests
"""

import io
import os
import time
import unittest
from datetime import datetime, timezone
from unittest.mock import MagicMock, patch

import jwt
from botocore.response import StreamingBody
from cryptography.hazmat.primitives.asymmetric import rsa
from fastapi.testclient import TestClient

from ptmdatabase.Back_end import access, storage
from ptmdatabase.Back_end.admin_app import app as admin_app
from ptmdatabase.Back_end.main import app as upload_app


ADMIN = "manager@example.org"
ISSUER = "https://test-team.cloudflareaccess.com"
AUDIENCE = "test-application"
FILE_DATA = b">first\r\nACDE\r\n>second\nFGHI\n"
FORM = {
    "filename": "case.1.fasta",
    "username": "test-user",
    "organization": "test-org",
    "lab_pi": "test-pi",
}


class R2ManagementTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.signer = rsa.generate_private_key(public_exponent=65537, key_size=2048)

    def setUp(self):
        self.enterContext(patch.dict(os.environ, {
            "PTM_UPLOAD_TOKEN": "test-upload-token",
            "PTM_ADMIN_EMAIL": ADMIN,
            "CF_ACCESS_TEAM_DOMAIN": ISSUER,
            "CF_ACCESS_AUD": AUDIENCE,
        }))
        local_jwks = MagicMock()
        local_jwks.get_signing_key_from_jwt.return_value.key = self.signer.public_key()
        self.enterContext(patch.object(access, "_jwks_client", return_value=local_jwks))
        self.objects = MagicMock()
        self.bucket = self.enterContext(
            patch.object(storage, "get_bucket", return_value=(self.objects, "test-bucket"))
        )
        self.http = self.enterContext(TestClient(admin_app))
        self.upload_http = self.enterContext(TestClient(upload_app))

    def admin_headers(self, signing_key=None, **overrides):
        now = int(time.time())
        claims = {"iss": ISSUER, "aud": AUDIENCE, "email": ADMIN, "sub": "test-user-id",
                  "iat": now - 60, "exp": now + 60, "type": "app"}
        token = jwt.encode({**claims, **overrides}, signing_key or self.signer, algorithm="RS256",
                           headers={"kid": "test-key"})
        return {"Cf-Access-Jwt-Assertion": token}

    def upload(self, token="test-upload-token", filename=FORM["filename"]):
        return self.upload_http.post(
            "/upload-fasta/",
            files={"file": (filename, FILE_DATA, "text/plain")},
            data={**FORM, "filename": filename},
            headers={"X-Upload-Token": token},
        )

    def test_upload_list_download_delete(self):
        def check_upload(stream, bucket, key, **kwargs):
            self.assertEqual(stream.read(), FILE_DATA)
            self.assertEqual(bucket, "test-bucket")
            self.assertTrue(key.startswith("uploads/"))
            self.assertTrue(key.endswith("/case.1.fasta"))

        self.objects.upload_fileobj.side_effect = check_upload
        upload = self.upload()
        self.assertEqual(upload.status_code, 200, upload.text)
        self.assertEqual(upload.json()["n_entries"], 2)
        key = upload.json()["saved_to"]
        self.assertEqual(self.objects.upload_fileobj.call_args.args[2], key)
        second_upload = self.upload()
        self.assertNotEqual(second_upload.json()["saved_to"], key)

        headers = self.admin_headers()
        self.assertEqual(self.http.get("/admin/", headers=headers).status_code, 200)
        self.objects.list_objects_v2.return_value = {"Contents": [
            {"Key": key, "Size": len(FILE_DATA), "LastModified": datetime.now(timezone.utc)}
        ]}
        listing = self.http.get("/admin/files", headers=headers)
        self.assertEqual(listing.status_code, 200, listing.text)
        self.assertEqual(listing.json()["files"][0]["key"], key)
        self.assertEqual(listing.json()["files"][0]["name"], FORM["filename"])
        self.assertEqual(self.objects.list_objects_v2.call_args.kwargs["Prefix"], "uploads/")

        self.objects.get_object.return_value = {
            "Body": StreamingBody(io.BytesIO(FILE_DATA), len(FILE_DATA)),
            "ContentLength": len(FILE_DATA),
        }
        params = {"key": key}
        download = self.http.get("/admin/download", params=params, headers=headers)
        self.assertEqual(download.content, FILE_DATA)
        self.assertIn("no-store", download.headers["cache-control"])
        self.objects.get_object.assert_called_once_with(Bucket="test-bucket", Key=key)

        delete = self.http.delete("/admin/files", params=params, headers=headers)
        self.assertEqual(delete.status_code, 403)
        self.objects.delete_object.assert_not_called()
        delete = self.http.delete("/admin/files", params=params,
                                  headers={**headers, "X-Confirm-Delete": "yes"})
        self.assertEqual(delete.status_code, 204, delete.text)
        self.objects.delete_object.assert_called_once_with(Bucket="test-bucket", Key=key)

    def test_admin_routes_check_identity_before_accessing_storage(self):
        other_signer = rsa.generate_private_key(public_exponent=65537, key_size=2048)
        invalid_headers = [
            {},
            {"Cf-Access-Authenticated-User-Email": ADMIN},
            self.admin_headers(signing_key=other_signer),
            self.admin_headers(email="somebody-else@example.org"),
            self.admin_headers(exp=int(time.time()) - 1),
            self.admin_headers(aud="another-app"),
            self.admin_headers(iss="https://other.cloudflareaccess.com"),
        ]
        routes = [("GET", "/admin/"), ("GET", "/admin/admin.js"), ("GET", "/admin/files"),
                  ("GET", "/admin/download"), ("DELETE", "/admin/files")]
        for headers in invalid_headers:
            for method, route in routes:
                with self.subTest(method=method, route=route, header_names=list(headers)):
                    response = self.http.request(method, route, params={"key": "uploads/file.fasta"},
                                                 headers={**headers, "X-Confirm-Delete": "yes"})
                    self.assertIn(response.status_code, (401, 403))
        self.bucket.assert_not_called()

    def test_services_expose_separate_routes(self):
        headers = self.admin_headers()
        self.assertEqual(self.upload_http.get("/admin/files", headers=headers).status_code, 404)
        self.assertEqual(self.http.post("/upload-fasta/").status_code, 404)

    def test_unconfigured_email_disables_admin_access(self):
        with patch.dict(os.environ, {"PTM_ADMIN_EMAIL": ""}):
            response = self.http.get("/admin/files", headers=self.admin_headers())
        self.assertEqual(response.status_code, 503)
        self.bucket.assert_not_called()

    def test_upload_token_and_keys_are_enforced(self):
        self.assertEqual(self.upload(token="incorrect").status_code, 401)
        self.assertEqual(self.upload(filename="../file.fasta").status_code, 400)
        self.objects.upload_fileobj.assert_not_called()
        headers = {**self.admin_headers(), "X-Confirm-Delete": "yes"}
        for method, path in [("GET", "/admin/download"), ("DELETE", "/admin/files")]:
            response = self.http.request(method, path, params={"key": "other/file.fasta"},
                                         headers=headers)
            self.assertEqual(response.status_code, 400)
        self.objects.get_object.assert_not_called()
        self.objects.delete_object.assert_not_called()
