"""Materialize exactly the committed Lake manifest under the setup lock."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile


def git(repo, *args):
    subprocess.run(["git", "-C", repo, *args], check=True)


def main(packages):
    entries = json.loads(Path("lake-manifest.json").read_text())["packages"]
    for entry in entries:
        name, url, revision = (entry[key] for key in ("name", "url", "rev"))
        dest = packages / name
        if entry["type"] != "git":
            raise ValueError(f"{name} must be pinned in the manifest by Git revision")
        if not dest.exists():
            with tempfile.TemporaryDirectory(dir=packages, prefix=f".{name}-") as staging:
                repo = Path(staging) / "checkout"
                repo.mkdir()
                git(repo, "init", "--quiet")
                git(repo, "remote", "add", "origin", url)
                git(repo, "fetch", "--quiet", "--depth=1", "origin", revision)
                git(repo, "checkout", "--quiet", "--detach", revision)
                repo.rename(dest)
        actual = subprocess.check_output(["git", "-C", dest, "rev-parse", "HEAD"], text=True).strip()
        if actual != revision:
            raise ValueError(f"{dest} is at {actual}, expected {revision}. Move it aside and retry.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
