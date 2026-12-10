from fastapi import FastAPI
from fastapi.responses import RedirectResponse

if __package__:
    from .admin import router
else:
    from admin import router


app = FastAPI(title="FASTA file administration", openapi_url=None)
app.include_router(router)


@app.get("/", include_in_schema=False)
def index():
    return RedirectResponse("/admin/", headers={"Cache-Control": "no-store"})
