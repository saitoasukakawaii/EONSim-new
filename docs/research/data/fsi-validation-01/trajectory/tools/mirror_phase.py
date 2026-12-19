"""Mirror phase metadata and fields so archived PETSc streams stay on their storage volume."""

import argparse
import base64
import getpass
import hashlib
import json
from pathlib import Path, PurePosixPath
import shlex
import sys
import tarfile
import tempfile
import time
import uuid


def strict_host(paramiko, expected):
    class CheckedKey(paramiko.MissingHostKeyPolicy):
        def missing_host_key(self, client, hostname, key):
            digest = hashlib.sha256(key.asbytes()).digest()
            actual = "SHA256:" + base64.b64encode(digest).decode().rstrip("=")
            if actual != expected:
                raise ValueError(f"SSH host fingerprint differs: {actual}")

    return CheckedKey()


def read(sftp, path):
    with sftp.open(str(path), "rb") as stream:
        return stream.read()


def publication(sftp, path):
    return json.loads(read(sftp, path))


def record_step(sftp, files, step_publication):
    item = publication(sftp, step_publication)
    step_directory = PurePosixPath(item["server_directory"])
    manifest = step_directory / "step-evidence.sha256"
    contents = read(sftp, manifest)
    if hashlib.sha256(contents).hexdigest() != item["evidence_sha256"]:
        raise ValueError(f"Publication and step manifest disagree: {step_publication}")
    files.update((step_publication, manifest))
    executable = shlex.split(read(sftp, step_directory / "launch-command.txt").decode())
    files.add(PurePosixPath(executable[executable.index("-case") - 1]))
    expected = {manifest: item["evidence_sha256"]}
    for entry in contents.decode().splitlines():
        sha, name = entry.split(maxsplit=1)
        name = PurePosixPath(name.removeprefix("./"))
        if name.is_absolute() or ".." in name.parts:
            raise ValueError(f"Unexpected step manifest path: {name}")
        if not str(name).endswith(".petsc.gz"):
            files.add(step_directory / name)
            expected[step_directory / name] = sha
    return expected


def common_files(sftp, stage, row_map, capture):
    files = {stage / name for name in ("predecessor-independent.json", "slurm-job.txt")}
    predecessor_hash, predecessor_name = read(sftp, stage / "predecessor-publication.sha256").decode().split(maxsplit=1)
    predecessor = PurePosixPath(predecessor_name.strip())
    if hashlib.sha256(read(sftp, predecessor)).hexdigest() != predecessor_hash:
        raise ValueError("Predecessor publication changed")
    files.add(predecessor)
    previous = publication(sftp, predecessor)
    if previous["schema"] == "fsi-val01-phase-publication-v1":
        predecessor = PurePosixPath(previous["last_publication"])
        if hashlib.sha256(read(sftp, predecessor)).hexdigest() != previous["last_publication_sha256"]:
            raise ValueError("Predecessor step publication changed")
    record_step(sftp, files, predecessor)
    files.update((capture, row_map / "arm-receipt.json"))
    files.update(row_map / f"rows-{i}.csv" for i in range(32))
    return files


def collect(sftp, stage, row_map, capture):
    files = common_files(sftp, stage, row_map, capture)
    stage_publication = stage / "publication.json"
    archive = publication(sftp, stage_publication)
    if archive["schema"] != "fsi-val01-phase-publication-v1":
        raise ValueError("Expected a milestone publication for phase 4, 20, or 80")
    files.update(stage / name for name in ("publication.json", "stage.exit", "step-publications.txt",
                                           "predecessor-publication.sha256"))
    for receipt in archive["step_publications"]:
        path = PurePosixPath(receipt["path"])
        if hashlib.sha256(read(sftp, path)).hexdigest() != receipt["sha256"]:
            raise ValueError(f"Step publication changed: {path}")
        record_step(sftp, files, path)
    return files


def digest(path):
    with path.open("rb") as file:
        result = hashlib.sha256()
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def stream_files(client, root, files, destination, expected=None):
    names = {str(path.relative_to(root)) for path in files}
    if any("\x00" in name or ".." in PurePosixPath(name).parts for name in names):
        raise ValueError("Invalid archive member path")
    hashes = {str(path.relative_to(root)): sha for path, sha in (expected or {}).items()}
    for name in names:
        local = destination / name
        if local.is_file() and name in hashes and digest(local) != hashes[name]:
            backup = local.with_name(local.name + ".interrupted-" + uuid.uuid4().hex)
            local.rename(backup)
    names = {name for name in names if not (destination / name).is_file()}
    if not names:
        return
    command = "tar -C " + shlex.quote(str(root)) + " -cf - --null -T -"
    source, data, error = client.exec_command(command, timeout=180)
    source.write(("\0".join(sorted(names)) + "\0").encode())
    source.channel.shutdown_write()
    copied = set()
    with tarfile.open(fileobj=data, mode="r|") as tree:
        for item in tree:
            if not item.isfile() or item.name not in names or item.name in copied:
                raise ValueError(f"Unrequested mirror member: {item.name}")
            target = destination / item.name
            target.parent.mkdir(parents=True, exist_ok=True)
            result = hashlib.sha256()
            with tree.extractfile(item) as original, tempfile.NamedTemporaryFile(
                mode="wb", prefix=target.name + ".partial-", dir=target.parent, delete=False
            ) as out:
                for chunk in iter(lambda: original.read(1024 * 1024), b""):
                    out.write(chunk)
                    result.update(chunk)
            if item.name in hashes and result.hexdigest() != hashes[item.name]:
                raise ValueError(f"Copied mirror member disagrees with step manifest: {item.name}")
            Path(out.name).rename(target)
            copied.add(item.name)
    if data.channel.recv_exit_status() or copied != names:
        raise ValueError(f"Mirror incomplete: {sorted(names - copied)}; {error.read(2048).decode(errors='replace')}")
    print(f"Mirrored {len(copied)} files to {destination.resolve()}")


def make_visible(args, sftp, path):
    destination = args.mirror_root / str(path.relative_to(args.remote_root))
    data = read(sftp, path)
    if destination.is_file():
        if destination.read_bytes() != data:
            raise ValueError(f"Previously mirrored publication changed: {path}")
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="wb", prefix=destination.name + ".partial-",
                                     dir=destination.parent, delete=False) as file:
        file.write(data)
    Path(file.name).rename(destination)


def wait(sftp, path, exit_marker):
    while True:
        try:
            sftp.stat(str(path))
            return True
        except FileNotFoundError:
            try:
                sftp.stat(str(exit_marker))
                return False
            except FileNotFoundError:
                time.sleep(5)


def follow(connect, retryable, args, shared):
    prior = args.stage / "predecessor-publication.sha256"
    exit_marker = args.stage / "stage.exit"

    def request(operation):
        for attempt in range(5):
            try:
                with connect() as client, client.open_sftp() as sftp:
                    return operation(client, sftp)
            except retryable as error:
                if attempt == 4:
                    raise
                print(f"Reconnect after mirror transport error: {error}", file=sys.stderr, flush=True)
                time.sleep(5 * (attempt + 1))

    def prepare(client, sftp):
        if not wait(sftp, prior, exit_marker):
            raise ValueError("Phase exited before predecessor publication")
        stream_files(client, args.remote_root, shared | common_files(sftp, args.stage, args.row_map,
                                                                     args.capture_receipt), args.mirror_root)
        make_visible(args, sftp, prior)

    request(prepare)
    start = {4: 1, 20: 4, 80: 20}[args.through]
    job = args.stage.name.removeprefix("stage-job-")
    if not job.isdigit():
        raise ValueError("Unexpected stage job directory")
    for n in range(start + 1, args.through + 1):
        step = args.stage.parent / f"step-{n:03d}-job-{job}" / "publication.json"
        if (args.mirror_root / str(step.relative_to(args.remote_root))).is_file():
            continue

        def mirror_step(client, sftp):
            if not wait(sftp, step, exit_marker):
                make_visible(args, sftp, exit_marker)
                raise ValueError(f"Phase exited before publishing step {n}")
            files = set()
            expected = record_step(sftp, files, step)
            stream_files(client, args.remote_root, files - {step}, args.mirror_root, expected)
            make_visible(args, sftp, step)

        request(mirror_step)
    milestone = args.stage / "publication.json"

    def seal(client, sftp):
        if not wait(sftp, milestone, exit_marker):
            make_visible(args, sftp, exit_marker)
            raise ValueError("Phase exited before milestone publication")
        make_visible(args, sftp, milestone)
        wait(sftp, exit_marker, exit_marker)
        make_visible(args, sftp, exit_marker)

    request(seal)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=PurePosixPath)
    parser.add_argument("--mirror-root", type=Path, required=True)
    parser.add_argument("--remote-root", type=PurePosixPath, required=True)
    parser.add_argument("--row-map", type=PurePosixPath, required=True)
    parser.add_argument("--capture-receipt", type=PurePosixPath, required=True)
    parser.add_argument("--partition", type=PurePosixPath, required=True)
    parser.add_argument("--hostname", required=True)
    parser.add_argument("--port", type=int, default=22)
    parser.add_argument("--username", required=True)
    parser.add_argument("--host-key-sha256", required=True)
    parser.add_argument("--ssh-deps", type=Path, help="Path to an existing Paramiko dependency directory")
    parser.add_argument("--through", choices=(4, 20, 80), type=int, help="Follow the active phase until this endpoint")
    parser.add_argument("--resume", action="store_true", help="Continue an interrupted phase mirror")
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("Run without Python optimization")
    if args.resume and not args.through:
        parser.error("Resume requires --through")
    if args.ssh_deps:
        sys.path.insert(0, str(args.ssh_deps))
    import paramiko

    password = getpass.getpass("SSH password: ")

    def connect():
        client = paramiko.SSHClient()
        client.set_missing_host_key_policy(strict_host(paramiko, args.host_key_sha256))
        try:
            client.connect(args.hostname, port=args.port, username=args.username, password=password,
                           allow_agent=False, look_for_keys=False,
                           disabled_algorithms={"keys": ["ssh-ed25519", "rsa-sha2-256", "rsa-sha2-512", "ssh-rsa"]},
                           timeout=15)
            client.get_transport().set_keepalive(15)
        except Exception:
            client.close()
            raise
        return client

    args.mirror_root.mkdir(parents=True, exist_ok=args.resume)
    shared = {args.partition / "manifest.yaml"}
    shared.update(args.partition / f"rank_{i}.h5" for i in range(32))
    if args.through:
        follow(connect, (paramiko.SSHException, ConnectionError, TimeoutError, EOFError, tarfile.ReadError), args, shared)
    else:
        with connect() as client, client.open_sftp() as sftp:
            files = collect(sftp, args.stage, args.row_map, args.capture_receipt)
            stream_files(client, args.remote_root, files | shared, args.mirror_root)


if __name__ == "__main__":
    main()
