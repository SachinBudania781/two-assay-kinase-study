"""Fetch immutable source bytes. Cache hits must pass the same digest check as downloads."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import os
import shutil
import tempfile
import time
import urllib.request
import uuid
from .storage import LOCK, digest, save_json


def download(root, item):
    name, pin = item
    path = root / "raw" / name
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.stat().st_size != pin["bytes"] or digest(path) != pin["sha256"]:
            raise ValueError(f"Existing file differs from source lock: {name}")
        return dict(file=name, action="verified_cache")
    if "snapshot" in pin:
        # The Harvard index has a changing server-injected footer. Ship the
        # exact discovery response so its historical byte digest is reproducible.
        snapshot = Path(__file__).resolve().parents[1] / pin["snapshot"]
        if snapshot.stat().st_size != pin["bytes"] or digest(snapshot) != pin["sha256"]:
            raise ValueError(f"Bundled source snapshot differs from lock: {name}")
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as out:
            temp = Path(out.name)
            with snapshot.open("rb") as stream:
                shutil.copyfileobj(stream, out)
        try:
            os.replace(temp, path)
        finally:
            temp.unlink(missing_ok=True)
        return dict(file=name, action="bundled_snapshot")
    headers = {"User-Agent": "two-assay-kinase-study/0.1.0"}
    if pin["url"].startswith("https://api.github.com/"):
        headers["Accept"] = "application/vnd.github.raw+json"
    request = urllib.request.Request(pin["url"], headers=headers)
    for attempt in range(3):
        temp = None
        try:
            with urllib.request.urlopen(request, timeout=90) as response:
                with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as out:
                    temp = Path(out.name)
                    shutil.copyfileobj(response, out)
                modified = response.headers.get("Last-Modified")
            if temp.stat().st_size != pin["bytes"] or digest(temp) != pin["sha256"]:
                raise ValueError(f"Remote source differs from source lock: {name}")
            os.replace(temp, path)
            return dict(file=name, action="downloaded", retrieved_utc=datetime.now(timezone.utc).isoformat(),
                        http_last_modified=modified)
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2**attempt)
        finally:
            if temp is not None:
                temp.unlink(missing_ok=True)


def run(root):
    with ThreadPoolExecutor(max_workers=4) as pool:
        receipts = list(pool.map(lambda item: download(root,item), LOCK.items()))
    folder = root / "receipts"
    folder.mkdir(parents=True,exist_ok=True)
    save_json(folder / (uuid.uuid4().hex + ".json"), receipts)
    return dict(verified_files=len(receipts), downloaded=sum(r["action"]=="downloaded" for r in receipts),
                from_snapshot=sum(r["action"]=="bundled_snapshot" for r in receipts),
                bytes=sum(p["bytes"] for p in LOCK.values()))
