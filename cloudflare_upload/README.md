# Deploy the upload API to Cloudflare Workers

This directory is a Python Workers deployment of the FASTA upload API. It preserves POST /upload-fasta/, the multipart form fields, the X-Upload-Token header, and the uploads/ object layout used by the independent file manager. Files are limited to 20 MiB per upload in this deployment.

The FASTA_BUCKET binding connects directly to the existing proteoformdb bucket in the account selected during deployment. Cloudflare supplies bucket access through this binding. Configure PTM_UPLOAD_TOKEN as a Worker secret. The local project's .env remains for the local boto3 server.

## Prerequisites

Install Node.js LTS and uv, then open a new PowerShell window. Python Workers tooling uses Python 3.13 or newer through uv.

## Deploy

Run from this directory to log in and create the quota database:

~~~powershell
cd C:\Users\yhu39\Documents\lab\PTM_Database\cloudflare_upload
uv run pywrangler login
uv run pywrangler d1 create proteoformdb-upload-quota
~~~

Copy the returned database_id into the existing UPLOAD_QUOTA entry in wrangler.jsonc, replacing REPLACE_WITH_D1_DATABASE_ID. Keep the binding name UPLOAD_QUOTA. If the command offers to add a binding automatically, decline and update the existing entry.

Initialize the remote database, then deploy:

~~~powershell
uv run pywrangler d1 execute proteoformdb-upload-quota --remote --file schema.sql
~~~

Before accepting uploads, stop all upload clients, including the local boto3
API. Inventory existing R2 objects using the root project's configured .env and
Python environment, then initialize their storage baseline:

~~~powershell
..\.venv\Scripts\python.exe initialize_storage_quota.py
uv run pywrangler d1 execute proteoformdb-upload-quota --remote --file storage-baseline.sql
~~~

This inventory reads all objects in the bucket. The generated SQL initializes
the baseline once and accounts for earlier D1 upload reservations. Keep uploads
stopped until this command finishes. On upgrades, run schema.sql again before
initializing the new baseline table. Reapplying the baseline SQL preserves its
first value.

Deploy:

~~~powershell
uv run pywrangler deploy
uv run pywrangler secret put PTM_UPLOAD_TOKEN
~~~

The secret command prompts for the value. Enter the same strong token used in Streamlit's Secrets. The API returns 503 for uploads until this secret exists. If the account has multiple accounts, select the account containing proteoformdb.

Generate a token locally using python -c "import secrets; print(secrets.token_urlsafe(32))". Paste its output into the secret prompt and Streamlit Secrets. Avoid placing the secret in wrangler.jsonc.

## Upload protection

Default limits, chosen for an initial deployment:

| Setting | Default | Location |
| --- | --- | --- |
| Upload request rate | Approximately 10 requests per 60 seconds per Cloudflare location, shared by this app | ratelimits[0].simple |
| Individual file | 20 MiB | MAX_FILE_SIZE in src/main.py |
| Daily reserved uploads | 100 across all users | vars.DAILY_MAX_UPLOADS |
| Daily reserved file bytes | 1073741824 bytes (1 GiB) across all users | vars.DAILY_MAX_BYTES |
| Cumulative reserved bytes including initial bucket contents | 5000000000 bytes (5 GB) | vars.TOTAL_MAX_BYTES |

The built-in rate limiter is approximate and counts independently at each Cloudflare location. The daily quota uses one atomic conditional D1 statement for a global limit. Choose a rate limiter namespace_id unique within your account if 1001 is already in use elsewhere.

Files must have a .fasta extension, UTF-8 text, named > headers and nonempty protein sequences. Validation accepts the existing application's phospho, ac, ub and glycan annotations, including tags wrapped across lines. It validates structure rather than biological correctness.

Quota is reserved after validation and before the R2 write. An R2 failure retains its reservation, and a retry counts again. A new UTC day has a separate daily budget. The cumulative budget never resets. Deleting an object does not restore either allowance. This conservative cumulative accounting may stop uploads before the actual bucket contents reach 5 GB.

When a file would exceed the cumulative budget, the API returns HTTP 200 with
status ignored and reason total_storage_limit, and does not write the file to
R2. Streamlit shows an informational message and keeps its generated download
available. A smaller file can still fit into remaining space. Requests above
the daily or rate limits retain their 429 response.

To enforce the bucket-wide cap, route all future uploads through this Worker.
Direct R2 uploads, uploads through the separate local boto3 API, and other
tools bypass its accounting. Existing objects are counted by the initialization
step, which is required even for an empty bucket.

Changing these defaults requires redeploying. Both the D1 database and rate-limit binding must be available, or uploads return 503.

Inspect usage:

~~~powershell
uv run pywrangler d1 execute proteoformdb-upload-quota --remote --command "SELECT * FROM upload_usage ORDER BY day DESC LIMIT 7"
~~~

If the bucket has a specific jurisdiction, add its jurisdiction to the r2_buckets entry in wrangler.jsonc, for example "jurisdiction": "eu", matching the existing bucket settings.

After deployment, the CLI prints an HTTPS URL such as https://proteoformdb-upload-api.YOUR_SUBDOMAIN.workers.dev.

## Verify

1. Open the HTTPS URL. It should return status ok.
2. Open /docs, expand POST /upload-fasta/, and select Try it out.
3. Select a small FASTA file. Fill filename, username, organization, and lab_pi. Enter the Worker secret in x-upload-token and execute.
4. Expect HTTP 200 with status uploaded, saved_to and n_entries.
5. Find saved_to under proteoformdb in the R2 dashboard and download to compare with the original.
6. Retry with a wrong token. Expect 401 and no new object.
7. Send a .fasta file containing plain text without > headers. Expect 400 and no new object.
8. To test quota with a dedicated development deployment/database, set DAILY_MAX_UPLOADS to 1 and deploy. The first valid upload is admitted and the next returns 429. Restore the intended quota and redeploy. Avoid repeatedly uploading large files just to test limits.
9. In a dedicated development database with an initialized empty baseline, set TOTAL_MAX_BYTES to a small test value such as 100. Upload a valid 60-byte FASTA, then another 60-byte FASTA. The second returns HTTP 200 with status ignored, and no second object appears. Restore the production limit and redeploy.

Pure Python validation and quota checks can run without Cloudflare:

~~~powershell
python -m unittest discover -s tests
~~~

## Connect Streamlit Cloud

In the Streamlit application's Settings > Secrets, enter:

~~~toml
PTM_BACKEND_URL = "https://proteoformdb-upload-api.YOUR_SUBDOMAIN.workers.dev"
PTM_UPLOAD_TOKEN = "THE_SAME_WORKER_SECRET"
~~~

Save and restart the Streamlit app, then generate a FASTA. The upload request must use the final HTTPS base URL without /upload-fasta/ appended. The application appends that path.

## Local Worker development

Create .dev.vars in this directory with PTM_UPLOAD_TOKEN set to a test token, then run uv run pywrangler dev. By default R2 is simulated locally. A local upload does not appear in the Cloudflare bucket. A deployed Worker uses the real binding.

## References

- [Python Workers and FastAPI](https://developers.cloudflare.com/workers/languages/python/packages/fastapi/)
- [R2 bindings](https://developers.cloudflare.com/r2/get-started/workers-api/)
- [Worker secrets](https://developers.cloudflare.com/workers/configuration/secrets/)
