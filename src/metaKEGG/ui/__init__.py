"""Local browser interface for the metaKEGG pipelines."""

from importlib.util import find_spec


def main():
    if any(find_spec(name) is None for name in ("fastapi", "uvicorn", "python_multipart")):
        raise SystemExit("Install the browser interface with python -m pip install 'metaKEGG[ui]'.")
    from .server import main as serve

    serve()
