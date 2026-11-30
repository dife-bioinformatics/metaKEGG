import asyncio
import json
from pathlib import Path
import sys
from zipfile import ZipFile

from .. import PipelineAsync
from .analyses import ANALYSES


async def run(job):
    name = job["analysis"]
    if name not in ANALYSES:
        raise ValueError("Choose a metaKEGG analysis.")
    directory = Path(job["directory"])
    pipeline = PipelineAsync(output_folder_name=str(directory / "results"), **job["pipeline"])
    await getattr(pipeline, name)(**job["options"])

    files = sorted(file for file in (directory / "results").iterdir() if file.is_file())
    if not files:
        raise RuntimeError("The pipeline did not produce any results.")
    with ZipFile(directory / "results.zip", "w") as archive:
        for file in files:
            archive.write(file, arcname=file.name)


if __name__ == "__main__":
    try:
        asyncio.run(run(json.load(sys.stdin)))
    except Exception as error:
        print(str(error) or type(error).__name__)
        sys.exit(1)
