import argparse
import asyncio
from collections import deque
from contextlib import asynccontextmanager
from hashlib import sha256
import json
from pathlib import Path
import os
import re
from shutil import copyfile, copyfileobj, rmtree
import sys
from tempfile import TemporaryDirectory
from threading import Thread
from uuid import uuid4
import webbrowser

from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, HTMLResponse
from fastapi.staticfiles import StaticFiles
from starlette.datastructures import UploadFile
from starlette.middleware.trustedhost import TrustedHostMiddleware

from .analyses import describe_analyses


STATIC = Path(__file__).parent / "static"
EXAMPLES = Path(__file__).with_name("examples")
if not EXAMPLES.is_dir():
    EXAMPLES = Path(__file__).resolve().parents[3] / "examples"
WORKBOOK_EXTENSIONS = {".xlsx", ".xls", ".xlsm"}
METADATA_EXTENSIONS = {".xlsx", ".xls", ".csv", ".tsv"}
UPLOAD_LIMIT = 128 * 1024 * 1024


def field_values(form, fields, defaults=None):
    values = {}
    defaults = defaults or {}
    for field in fields:
        name, kind = field["name"], field["kind"]
        if name not in form:
            values[name] = defaults.get(name, field["default"])
            continue
        raw = form[name]
        if not isinstance(raw, str):
            raise ValueError(f"{field['label']} must be a setting.")
        raw = raw.strip()
        if kind == "checkbox":
            values[name] = raw == "on"
        elif kind in {"integer", "probability"}:
            if not raw:
                values[name] = None
                continue
            try:
                value = int(raw) if kind == "integer" else float(raw)
                if value < 0 or (kind == "probability" and not 0 <= value <= 1):
                    raise ValueError
            except ValueError as error:
                expected = "a nonnegative integer" if kind == "integer" else "a number between 0 and 1"
                raise ValueError(f"{field['label']} must be {expected}.") from error
            values[name] = value
        elif kind == "compound_list":
            compounds = []
            for line in raw.splitlines():
                label = line.strip()
                ids = label.replace(",", " ").split()
                if ids and all(re.fullmatch(r"[CDGcdg][0-9]{5}", compound_id) for compound_id in ids):
                    compounds.extend(compound_id.upper() for compound_id in ids)
                elif label:
                    compounds.append(label)
            values[name] = compounds
        elif kind == "optional":
            values[name] = raw or None
        else:
            if not raw:
                raise ValueError(f"Enter a value for {field['label'].lower()}.")
            values[name] = raw
    return values


def save_upload(source, folder, extensions, label):
    if not isinstance(source, UploadFile) or not source.filename or source.size == 0:
        raise ValueError(f"Choose a {label.lower()} file.")
    name = source.filename.replace("\\", "/").split("/")[-1]
    name = re.sub(r'[<>:"|?*\x00-\x1f]', "_", name)
    if Path(name).suffix.lower() not in extensions:
        raise ValueError(f"{label} accepts {', '.join(sorted(extensions))} files.")
    folder.mkdir(parents=True)
    destination = folder / name
    with destination.open("wb") as stream:
        copyfileobj(source.file, stream)
    return str(destination)


def save_example(examples, name, folder):
    folder.mkdir(parents=True)
    destination = folder / name
    copyfile(examples / name, destination)
    return str(destination)


def prepare_job(name, analysis, form, directory, examples):
    example = analysis["example"] if form.get("example") == "1" else None
    if form.get("example") == "1" and example is None:
        raise ValueError("Example files are unavailable for this analysis.")
    inputs = directory / "inputs"
    if example:
        workbooks = [save_example(examples, file, inputs / str(i))
                     for i, file in enumerate(example["workbooks"])]
    else:
        uploads = [file for file in form.getlist("workbooks") if isinstance(file, UploadFile) and file.filename]
        if analysis["multiple"] and len(uploads) < 2:
            raise ValueError("Choose at least two workbooks.")
        if not analysis["multiple"] and len(uploads) != 1:
            raise ValueError("Choose one Excel workbook.")
        workbooks = [save_upload(file, inputs / str(i), WORKBOOK_EXTENSIONS, "Excel workbook")
                     for i, file in enumerate(uploads)]

    constructor = field_values(form, analysis["workbook_fields"] + analysis["metabolomics_fields"] + analysis["export_fields"])
    constructor["input_file_path"] = workbooks if analysis["multiple"] else workbooks[0]
    options = field_values(form, analysis["filter_fields"])
    if analysis["multiple"]:
        labels = [label.strip() for label in form.getlist("input_label") if isinstance(label, str)]
        if len(labels) != len(workbooks) or not all(labels):
            raise ValueError("Give each workbook a label.")
        if len(set(labels)) != len(labels) or any("+" in label for label in labels):
            raise ValueError("Give each workbook a unique label without a plus sign.")
        options["input_label"] = labels

    for section in analysis["metadata"]:
        field, label = section["name"], section["label"]
        if example:
            options[field] = save_example(examples, example["metadata"][field], inputs / field)
        else:
            options[field] = save_upload(form.get(field), inputs / field, METADATA_EXTENSIONS, label)
        options.update(field_values(form, section["fields"], example["values"] if example else None))

    return {"analysis": name, "directory": str(directory), "pipeline": constructor, "options": options}


async def run_job(job, payload, slot):
    # ponytail: serialize local jobs so batch rendering and KEGG pacing stay predictable.
    async with slot:
        job["status"] = "running"
        process = None
        try:
            environment = dict(os.environ, MPLBACKEND="Agg", PYTHONIOENCODING="utf-8")
            process = await asyncio.create_subprocess_exec(
                sys.executable, "-B", "-u", "-m", f"{__package__}.worker",
                stdin=asyncio.subprocess.PIPE, stdout=asyncio.subprocess.PIPE,
                stderr=asyncio.subprocess.STDOUT, limit=1024 * 1024, env=environment)
            process.stdin.write(json.dumps(payload).encode("utf-8"))
            await process.stdin.drain()
            process.stdin.close()
            async for line in process.stdout:
                message = line.decode("utf-8", errors="replace").strip()
                if message:
                    job["logs"].append(message[:2000])
            if await process.wait() == 0:
                job["files"] = sorted(path.name for path in (job["directory"] / "results").iterdir() if path.is_file())
                job["status"] = "success"
            else:
                job["status"] = "failed"
                job["error"] = job["logs"][-1] if job["logs"] else "The analysis process ended unexpectedly."
        except Exception as error:
            job["status"] = "failed"
            job["error"] = str(error) or "The analysis process ended unexpectedly."
        finally:
            if process is not None and process.returncode is None:
                try:
                    process.kill()
                except ProcessLookupError:
                    pass
                await process.communicate()


def create_app(examples=EXAMPLES):
    analyses = describe_analyses(examples)

    @asynccontextmanager
    async def lifespan(app):
        with TemporaryDirectory(prefix="metakegg-ui-") as directory:
            app.state.directory = Path(directory)
            app.state.jobs = {}
            app.state.tasks = set()
            app.state.slot = asyncio.Semaphore(1)
            try:
                yield
            finally:
                for task in app.state.tasks:
                    task.cancel()
                await asyncio.gather(*app.state.tasks, return_exceptions=True)

    app = FastAPI(title="metaKEGG", lifespan=lifespan, docs_url=None, redoc_url=None, openapi_url=None)
    app.add_middleware(TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost"])
    app.mount("/static", StaticFiles(directory=STATIC), name="static")

    def get_job(id):
        job = app.state.jobs.get(id)
        if job is None:
            raise HTTPException(status_code=404, detail="This run is unavailable in the local session.")
        return job

    @app.get("/")
    def home():
        html = (STATIC / "index.html").read_text(encoding="utf-8")
        for name in ("ui.css", "ui.js", "metakegg-logo.svg"):
            version = sha256((STATIC / name).read_bytes()).hexdigest()[:12]
            url = f"/static/{name}"
            html = html.replace(f'"{url}"', f'"{url}?v={version}"')
        return HTMLResponse(html, headers={"Cache-Control": "no-cache"})

    @app.get("/api/analyses")
    async def analysis_options():
        return analyses

    @app.post("/api/runs", status_code=202)
    async def start_run(request: Request):
        if request.headers.get("x-metakegg-ui") != "1":
            raise HTTPException(status_code=403, detail="Start the analysis from the local interface.")
        length = request.headers.get("content-length", "")
        if not length.isdecimal() or int(length) > UPLOAD_LIMIT:
            raise HTTPException(status_code=413, detail="Choose files totaling less than 128 MB.")
        async with request.form(max_files=100, max_fields=150) as form:
            name = form.get("analysis")
            if not isinstance(name, str) or name not in analyses:
                raise HTTPException(status_code=400, detail="Choose a metaKEGG analysis.")
            id = uuid4().hex
            directory = app.state.directory / id
            try:
                payload = prepare_job(name, analyses[name], form, directory, examples)
            except (ValueError, OSError) as error:
                rmtree(directory, ignore_errors=True)
                raise HTTPException(status_code=400, detail=str(error)) from error
        job = {"directory": directory, "analysis": analyses[name]["label"], "status": "queued",
               "logs": deque(maxlen=240), "files": [], "error": None}
        app.state.jobs[id] = job
        task = asyncio.create_task(run_job(job, payload, app.state.slot))
        app.state.tasks.add(task)
        task.add_done_callback(app.state.tasks.discard)
        return {"id": id}

    @app.get("/api/runs/{id}")
    async def run_status(id: str):
        job = get_job(id)
        return {"analysis": job["analysis"], "status": job["status"], "logs": list(job["logs"]),
                "files": job["files"], "error": job["error"]}

    @app.get("/api/runs/{id}/download")
    async def download(id: str):
        job = get_job(id)
        if job["status"] != "success":
            raise HTTPException(status_code=409, detail="The results are still unavailable.")
        return FileResponse(job["directory"] / "results.zip", filename="metaKEGG-results.zip")

    @app.get("/api/runs/{id}/files/{name}")
    async def result_file(id: str, name: str):
        job = get_job(id)
        if name not in job["files"]:
            raise HTTPException(status_code=404, detail="This result file is unavailable.")
        disposition = "inline" if name.lower().endswith(".pdf") else "attachment"
        return FileResponse(job["directory"] / "results" / name,
                            filename=name, content_disposition_type=disposition)

    return app


def open_browser(url):
    try:
        if webbrowser.open_new_tab(url):
            return
    except (OSError, webbrowser.Error):
        pass
    print(f"Open metaKEGG in your browser at {url}.", file=sys.stderr)


def main():
    import uvicorn

    parser = argparse.ArgumentParser(description="Run the local metaKEGG interface.")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()

    class LocalServer(uvicorn.Server):
        async def startup(self, sockets=None):
            await super().startup(sockets=sockets)
            if self.started:
                host, port = self.servers[0].sockets[0].getsockname()
                url = f"http://{host}:{port}"
                Thread(target=open_browser, args=(url,), daemon=True).start()

    server = LocalServer(uvicorn.Config(create_app(), host="127.0.0.1", port=args.port))
    server.run()
    if not server.started:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
