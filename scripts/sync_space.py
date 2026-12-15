"""Upload the serving Space payload to the Hugging Face Space repo.

The payload is `backend/` (service code and deployment files) plus the local
`prediction/` and `dataIngestion/` packages the app imports, staged together so
the flat Space repo is self-contained. The deployment files (Dockerfile,
requirements.txt, README.md, .dockerignore) go to the Space root. The code goes
to `backend/` at the Space root, so `backend.main` and `backend.app` import the
same way locally and on the Space.

Two transports:

  ssh   git over SSH (default when HF_TOKEN is unset)
  api   huggingface_hub with a write token

Configuration comes from the environment or a gitignored .env.hf:

    HF_SPACE=user/space-name
    HF_TRANSPORT=auto            # auto | ssh | api; default auto
    HF_TOKEN=hf_...              # only for api mode

Examples:

    uv run python scripts/sync_space.py --dry-run
    uv run python scripts/sync_space.py --transport ssh --reason manual
    uv run --with "huggingface_hub>=0.27" python scripts/sync_space.py --transport api

SSH mode uses the remote git@hf.co:spaces/<HF_SPACE>. It clones the Space into a
temporary directory, mirrors the staged payload into it (rsync --delete,
preserving .git and .gitattributes), commits and pushes to main. No HF token is
involved.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def load_env_file(path: Path) -> None:
    if not path.exists():
        return
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        if key.startswith("export "):
            key = key[7:].strip()
        value = value.strip().strip('"').strip("'")
        if key and key not in os.environ:
            os.environ[key] = value


def _run(command: list[str], env: dict[str, str]) -> None:
    result = subprocess.run(command, env=env, text=True, capture_output=True)
    if result.returncode != 0:
        if result.stdout:
            print(result.stdout, file=sys.stderr)
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        raise subprocess.CalledProcessError(result.returncode, command)


def mirror(src: Path, dst: Path) -> None:
    """Copy src/ over dst/, deleting files not in src, keeping .git and .gitattributes."""
    if shutil.which("rsync"):
        _run(
            [
                "rsync",
                "-a",
                "--delete",
                "--exclude",
                ".git",
                "--exclude",
                ".gitattributes",
                "--exclude",
                "__pycache__",
                "--exclude",
                "*.pyc",
                "--exclude",
                ".venv",
                f"{src}/",
                f"{dst}/",
            ],
            os.environ.copy(),
        )
        return
    for child in dst.iterdir():
        if child.name in {".git", ".gitattributes"}:
            continue
        if child.is_dir():
            shutil.rmtree(child)
        else:
            child.unlink()
    shutil.copytree(
        src,
        dst,
        dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".venv"),
    )


SPACE_ROOT_FILES = ("Dockerfile", "README.md", "requirements.txt", ".dockerignore")


def stage(root: Path, folder: Path) -> Path:
    """Build the Space payload.

    Deployment files go to the Space root. The folder itself is copied as a
    package (`backend/`), so the same import path works locally and on the
    Space. `prediction/` and `dataIngestion/` sit at the Space root as well.
    """
    staging = Path(tempfile.mkdtemp(prefix="annotacell-space-"))
    skip = shutil.ignore_patterns(
        "__pycache__", "*.pyc", "*.sqlite", "*.sqlite.part", "*.ipynb", ".venv",
        *SPACE_ROOT_FILES,
    )
    for name in SPACE_ROOT_FILES:
        source = folder / name
        if source.is_file():
            shutil.copy2(source, staging / name)
    if folder.is_dir():
        shutil.copytree(folder, staging / folder.name, ignore=skip)
    for package in ("prediction", "dataIngestion"):
        source = root / package
        if not source.is_dir():
            continue
        shutil.copytree(
            source,
            staging / package,
            # panels.py needs the AnnData stack and is never imported by the
            # app; ontology_index.json belongs to the retired gen-1 script.
            ignore=shutil.ignore_patterns(
                "__pycache__", "*.pyc", "*.ipynb", ".cache", "cellxgene*.sqlite",
                "ontology_index.json", "panels.py", "dataIngestion.py",
                "marker_gene_blacklist.json",
            ),
        )
    return staging


def upload_ssh(space: str, folder: Path, reason: str) -> int:
    remote = f"git@hf.co:spaces/{space}"
    env = os.environ.copy()
    env.setdefault("GIT_SSH_COMMAND", "ssh -o BatchMode=yes")
    print(f"ssh remote: {remote}")

    for attempt in range(2):
        tmp = Path(tempfile.mkdtemp(prefix="hf-space-"))
        try:
            _run(["git", "clone", "--depth", "1", remote, str(tmp)], env)
            mirror(folder, tmp)
            _run(["git", "-C", str(tmp), "add", "-A"], env)
            changed = subprocess.run(
                ["git", "-C", str(tmp), "diff", "--cached", "--quiet"],
                env=env,
            ).returncode
            if changed == 0:
                print("no changes to upload")
                return 0
            _run(
                [
                    "git",
                    "-C",
                    str(tmp),
                    "-c",
                    "user.name=annotacell space sync",
                    "-c",
                    "user.email=sync@localhost",
                    "commit",
                    "-m",
                    f"Sync space: {reason}",
                ],
                env,
            )
            _run(["git", "-C", str(tmp), "push", "origin", "HEAD:main"], env)
            print(f"uploaded to {space}")
            return 0
        except subprocess.CalledProcessError as exc:
            print(
                f"ssh sync attempt {attempt + 1} failed (exit {exc.returncode})",
                file=sys.stderr,
            )
            if attempt == 0:
                time.sleep(2)
                continue
            raise
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    return 1


def upload_api(space: str, token: str, folder: Path, reason: str) -> int:
    try:
        from huggingface_hub import HfApi
    except ImportError:
        print(
            "error: huggingface_hub is not installed; run via "
            "`uv run --with huggingface_hub python scripts/sync_space.py --transport api`",
            file=sys.stderr,
        )
        return 2

    api = HfApi(token=token)
    api.create_repo(repo_id=space, repo_type="space", space_sdk="docker", exist_ok=True)
    commit = api.upload_folder(
        folder_path=str(folder),
        repo_id=space,
        repo_type="space",
        commit_message=f"Sync space: {reason}",
        ignore_patterns=["__pycache__/*", "*.pyc", ".venv/*", ".git/*"],
        # The SSH path mirrors with rsync --delete; without this the API path
        # only adds, so files removed from the payload survive on the Space.
        delete_patterns=["*"],
    )
    url = getattr(commit, "commit_url", None) or getattr(commit, "pr_url", None)
    print(f"uploaded to {space}" + (f" ({url})" if url else ""))
    return 0


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--space", default=None, help="HF Space repo id (overrides HF_SPACE)")
    parser.add_argument("--token", default=None, help="HF write token (overrides HF_TOKEN)")
    parser.add_argument("--transport", choices=["auto", "ssh", "api"], default=None)
    parser.add_argument("--folder", default="backend", help="folder to upload (default: backend)")
    parser.add_argument("--env-file", default=".env.hf", help="credentials file (default: .env.hf)")
    parser.add_argument("--reason", default="manual", help="commit message suffix")
    parser.add_argument("--dry-run", action="store_true", help="list files, do not upload")
    args = parser.parse_args()

    load_env_file(root / args.env_file)
    token = args.token or os.environ.get("HF_TOKEN")
    if not token:
        try:
            from huggingface_hub import get_token
        except ImportError:
            pass
        else:
            token = get_token()
    space = args.space or os.environ.get("HF_SPACE")
    transport = args.transport or os.environ.get("HF_TRANSPORT", "auto")
    if transport == "auto":
        transport = "api" if token else "ssh"
    folder = (root / args.folder).resolve()
    if not folder.is_dir():
        print(f"error: {folder} is not a directory", file=sys.stderr)
        return 2
    staged = stage(root, folder)
    folder = staged

    files = sorted(
        path.relative_to(folder)
        for path in folder.rglob("*")
        if path.is_file()
        and "__pycache__" not in path.parts
        and path.suffix != ".pyc"
        and ".venv" not in path.parts
        and ".git" not in path.parts
    )
    print(f"transport: {transport}")
    print(f"payload: {folder}")
    print(f"space files: {len(files)}")
    for path in files:
        print(f"  {path}")

    if args.dry_run:
        print("dry run: nothing uploaded")
        shutil.rmtree(folder, ignore_errors=True)
        return 0
    if not space:
        print("error: set HF_SPACE in the environment or .env.hf", file=sys.stderr)
        return 2
    try:
        if transport == "ssh":
            return upload_ssh(space, folder, args.reason)
        if not token:
            print("error: api transport requires HF_TOKEN", file=sys.stderr)
            return 2
        return upload_api(space, token, folder, args.reason)
    finally:
        shutil.rmtree(folder, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
