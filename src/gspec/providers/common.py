"""Wave B0 shared provider infrastructure: the generic get_db pipeline.

Every concrete provider (Wave B1..B12) is a :class:`Provider` value — a name,
a description, a tuple of source URLs, a dbtype, and a ``transform`` that
turns downloaded files into typed ``Record``s. :func:`fetch_provider` runs
the generic abricate-get_db flow around it: download each URL into a scratch
workdir under ``db_dir``, transform, normalize sequences and function classes
(upstream load_fasta semantics), dedupe by exact normalized sequence
(first wins), sort by gene, persist ``records.jsonl``, then delegate to
:func:`gspec.db.build.build_database` for the ``sequences`` FASTA, the BLAST
index, and the manifest (written last, certifying the build).

Upstream's ``is_full_gene`` is deliberately NOT ported: its map result is
discarded — a no-op.
"""

import os
import re
import shutil
import sys
import urllib.request
import zipfile
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from http.client import HTTPMessage
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import IO, Literal, Protocol
from urllib.parse import urlparse

from gspec import __version__
from gspec.db.build import build_database, validate_gene_sidecars, validate_records
from gspec.db.info_models import DbGuidance
from gspec.db.txn import staged_database
from gspec.errors import DatabaseError
from gspec.paths import manifest_path
from gspec.proctools import note
from gspec.providers.challenge import solve_challenge
from gspec.records import Manifest, Record, write_records

_NUCL_JUNK = re.compile(r"[^AGCT]")
_PROT_JUNK = re.compile(r"[^A-Z]")
_WHITESPACE = re.compile(r"\s+")
_CHUNK_BYTES = 1 << 20
# Allow large upstream archives while still refusing a runaway/compromised
# body before it fills the disk. One GiB is well above every catalog source.
_MAX_DOWNLOAD_BYTES = 1 << 30
_MAX_EXTRACTED_BYTES = 2 << 30
# Bounded fetch: socket.timeout (an OSError) already maps to DOWNLOAD_FAILED below.
_DOWNLOAD_TIMEOUT_SECONDS = 60
# Small enough to read quickly when a host answers with a WAF challenge page;
# the VFDB interstitial is ~48 KiB. A larger HTML body is not buffered further.
_CHALLENGE_BODY_LIMIT = 512 * 1024

# mgc.ac.cn (vfdb) 403s "Python-urllib" UAs specifically while serving
# browser-ish clients (Wave E diagnosis): the Mozilla compatibility token
# passes those naive UA filters and the gspec/<version> suffix still
# identifies the tool to servers that log it.
_USER_AGENT = f"Mozilla/5.0 (compatible; gspec/{__version__})"

Dbtype = Literal["nucl", "prot"]


@dataclass(frozen=True, slots=True)
class Provider:
    """One database provider: everything fetch_provider needs to know.

    ``transform`` receives the download workdir (each source URL saved under
    its basename) and yields Records; setting ``db`` to the provider name is
    the provider module's job. Sequences and function classes may arrive
    raw — fetch_provider normalizes both.

    ``vendor`` names the upstream maintainer organisation (NCBI, DTU CGE,
    Kaptive (klebgenomics), ...) — distinct from ``name``, which is the
    database name users pass to ``--db``. Every provider declares one.

    ``license`` pins the upstream content license when the rightsholder's
    terms demand it (CARD, VFDB-derived); None for providers whose terms
    are not pinned. Every provider downloads on fetch — nothing ships
    inside the wheel (license compliance: non-commercial terms must not
    ride an MIT-licensed distribution).
    """

    name: str
    description: str
    vendor: str
    source_urls: tuple[str, ...]
    dbtype: Dbtype
    transform: Callable[[Path], Iterable[Record]]
    license: str | None = None
    note: str = ""
    kind: Literal["gene"] = "gene"
    # What `gspec db info` reports beyond the catalog row: the literature the
    # content derives from and the caveats its interpretation depends on. The
    # usage recipe is synthesized from the database kind, so providers usually
    # declare references + caveats only.
    guidance: DbGuidance = field(default_factory=DbGuidance)
    # Optional committed gspec.typing/2 or /3 asset: validated against the
    # fetched records and copied to typing.json, with its schema tag recorded
    # in the manifest (the cluster-provider contract, gene path).
    typing: Path | None = None
    # Optional post-transform hook: (download workdir, staged db dir) -> None.
    # Providers that need non-record sidecars (typing/screen/floors documents,
    # raw protein FASTA for a companion command) write them here BEFORE the
    # manifest is stamped. The generic record pipeline stays unchanged.
    finalize: Callable[[Path, Path], None] | None = None
    # Sequence dedupe policy during fetch. "sequence" is the upstream
    # load_fasta semantics: any later record sharing an already-seen normalized
    # sequence is dropped. "gene_sequence" drops only an exact (gene, sequence)
    # repeat, preserving distinct gene aliases that share a sequence (the key
    # build_database's drop_exact_duplicates uses; spy_emm's typing asset names
    # both aliases). Defaults to "sequence".
    dedupe: Literal["sequence", "gene_sequence"] = "sequence"
    # Optional fallback source group used only when downloading the primary
    # ``source_urls`` fails with DOWNLOAD_FAILED. ``fallback_transform`` and
    # ``fallback_dbtype`` default to the primary ones when None; victors
    # overrides both because its official nucleotide download differs from the
    # GitHub protein snapshot used as the fallback.
    fallback_urls: tuple[str, ...] = ()
    fallback_transform: Callable[[Path], Iterable[Record]] | None = None
    fallback_dbtype: Dbtype | None = None


def natural_key(text: str) -> tuple[object, ...]:
    """Deterministic digit-aware sort key: ``t214`` sorts before ``t10303``.

    Providers write their records sorted by gene name so builds are
    reproducible; a plain lexical sort mis-orders digit-suffixed families
    (spa type t214 vs t10303), which also changes BLAST's tie-breaking among
    equal-scoring hits. Splitting digit runs makes the order numeric where
    the name is numeric and lexical otherwise.
    """
    parts = re.split(r"(\d+)", text)
    key: list[object] = []
    for part in parts:
        key.append(int(part) if part.isdigit() else part)
    return tuple(key)


def security_note(message: str) -> None:
    """A trust-boundary warning that survives ``--quiet`` (stderr only)."""
    print(f"gspec: WARNING: {message}", file=sys.stderr)


def safe_extractall(archive: zipfile.ZipFile, destination: Path) -> None:
    """Extract a ZIP after checking member paths and expanded size.

    ``ZipFile.extractall`` sanitizes absolute/parent paths but still trusts
    the advertised uncompressed sizes; a zip bomb can exhaust the disk. This
    wrapper rejects escaping members and caps the summed uncompressed size
    before any extraction.
    """
    destination = destination.resolve()
    total = 0
    for member in archive.infolist():
        member_path = Path(member.filename)
        if member_path.is_absolute() or ".." in member_path.parts:
            raise DatabaseError(
                f"unsafe archive member: {member.filename}",
                code="ARCHIVE_INVALID",
                context={"member": member.filename, "archive": str(destination)},
            )
        total += member.file_size
        if total > _MAX_EXTRACTED_BYTES:
            raise DatabaseError(
                f"archive expands beyond {_MAX_EXTRACTED_BYTES} bytes",
                code="ARCHIVE_TOO_LARGE",
                context={"archive": str(destination), "limit": str(_MAX_EXTRACTED_BYTES)},
            )
    archive.extractall(destination)


def url_basename(url: str) -> str:
    """Final path segment of a URL, query string excluded ('' for a bare host)."""
    return urlparse(url).path.rstrip("/").rsplit("/", 1)[-1]


def insecure_source_urls(urls: Sequence[str]) -> tuple[str, ...]:
    """The source URLs not protected by TLS (plain ``http://``).

    Flagging plain-HTTP sources keeps their integrity limitation visible in
    ``db fetch`` diagnostics."""
    return tuple(url for url in urls if urlparse(url).scheme == "http")


class _Readable(Protocol):
    """The part of a urlopen() response the download loop consumes."""

    def read(self, size: int = -1) -> bytes: ...


def _too_large(url: str) -> DatabaseError:
    return DatabaseError(
        f"download exceeds {_MAX_DOWNLOAD_BYTES} bytes: {url}",
        code="DOWNLOAD_TOO_LARGE",
        context={"url": url, "limit": str(_MAX_DOWNLOAD_BYTES)},
    )


def _copy_response(response: _Readable, out: IO[bytes], url: str, prefix: bytes = b"") -> None:
    """Stream ``response`` (after an optional already-read ``prefix``) to
    ``out``, enforcing the 1 GiB cap across both parts."""
    total = len(prefix)
    if total > _MAX_DOWNLOAD_BYTES:
        raise _too_large(url)
    if prefix:
        out.write(prefix)
    while chunk := response.read(_CHUNK_BYTES):
        total += len(chunk)
        if total > _MAX_DOWNLOAD_BYTES:
            raise _too_large(url)
        out.write(chunk)


def _fetch_to(url: str, temp: Path, headers: dict[str, str]) -> dict[str, str] | None:
    """Download ``url`` into ``temp``; return retry headers when the body is
    a WAF proof-of-work challenge page instead of the requested file."""
    request = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(request, timeout=_DOWNLOAD_TIMEOUT_SECONDS) as response:
        response_headers = getattr(response, "headers", None)
        content_type = (
            response_headers.get("Content-Type", "")
            if isinstance(response_headers, HTTPMessage)
            else ""
        )
        with temp.open("wb") as out:
            if "html" in content_type.lower():
                body = response.read(_CHALLENGE_BODY_LIMIT)
                retry = solve_challenge(
                    url,
                    body,
                    user_agent=_USER_AGENT,
                    timeout=_DOWNLOAD_TIMEOUT_SECONDS,
                )
                if retry is not None:
                    return retry
                _copy_response(response, out, url, prefix=body)
            else:
                _copy_response(response, out, url)
    return None


def download_file(url: str, dest: Path) -> None:
    """Fetch ``url`` into ``dest`` atomically: urlopen a Request carrying
    the module User-Agent, stream the body into a hidden .part file beside
    ``dest`` in chunks, then os.replace. file:// URLs work (tests depend on
    it). A WAF proof-of-work challenge page (mgc.ac.cn/VFDB) is answered
    once and the download retried with the issued session cookie. Any
    URLError/OSError/ValueError becomes DatabaseError ``DOWNLOAD_FAILED``
    with the URL in context. No shell, ever.
    """
    temp = dest.with_name(f".{dest.name}.part")
    try:
        retry = _fetch_to(url, temp, {"User-Agent": _USER_AGENT})
        if retry is not None:
            retry = _fetch_to(url, temp, {"User-Agent": _USER_AGENT, **retry})
            if retry is not None:
                raise DatabaseError(
                    f"download still blocked by the anti-bot challenge after proof-of-work: {url}",
                    code="DOWNLOAD_FAILED",
                    context={"url": url, "challenge": "waf"},
                )
        os.replace(temp, dest)
    except (OSError, ValueError) as exc:
        raise DatabaseError(
            f"failed to download {url}: {exc}",
            code="DOWNLOAD_FAILED",
            context={"url": url},
        ) from exc
    finally:
        temp.unlink(missing_ok=True)


def _normalize_sequence(sequence: str, dbtype: Dbtype) -> str:
    """Uppercase; then nucl: non-AGCT -> 'N', prot: non-A-Z -> 'X'
    (upstream load_fasta semantics)."""
    upper = sequence.upper()
    match dbtype:
        case "nucl":
            return _NUCL_JUNK.sub("N", upper)
        case "prot":
            return _PROT_JUNK.sub("X", upper)


def _normalize_function(classes: Sequence[str]) -> tuple[str, ...]:
    """Sorted classes with each whitespace run collapsed to one '_'.

    Upstream sorts, joins with ';', then globally substitutes s/\\s+/_/g —
    ';' carries no whitespace, so per-class substitution is equivalent.
    """
    return tuple(_WHITESPACE.sub("_", drug_class) for drug_class in sorted(classes))


def _normalize_record(record: Record, dbtype: Dbtype) -> Record:
    """Apply the two per-record normalizations; db, gene, and the rest stay."""
    return record.model_copy(
        update={
            "sequence": _normalize_sequence(record.sequence, dbtype),
            "function": _normalize_function(record.function),
        }
    )


def _dedupe(
    records: Sequence[Record], *, dedupe: Literal["sequence", "gene_sequence"] = "sequence"
) -> tuple[tuple[Record, ...], int]:
    """Drop later duplicate records; first wins. Returns the kept records and
    the dropped count (for the caller's stderr note). With ``dedupe="sequence"``
    (the default, upstream load_fasta semantics) the key is the normalized
    SEQUENCE; with ``dedupe="gene_sequence"`` it is ``(gene, sequence)``, so
    distinct gene aliases sharing one sequence are retained. Duplicate gene
    NAMES with different sequences are allowed and kept in both modes.
    """
    seen_sequences: set[str] = set()
    seen_pairs: set[tuple[str, str]] = set()
    kept: list[Record] = []
    dropped = 0
    for record in records:
        if dedupe == "sequence":
            duplicate = record.sequence in seen_sequences
            seen_sequences.add(record.sequence)
        else:
            pair = (record.gene, record.sequence)
            duplicate = pair in seen_pairs
            seen_pairs.add(pair)
        if duplicate:
            dropped += 1
        else:
            kept.append(record)
    return tuple(kept), dropped


def fetch_provider(
    provider: Provider,
    db_dir: Path,
    *,
    fetched_at: str,
    force: bool = False,
    quiet: bool = True,
    debug: bool = False,
) -> Manifest:
    """Run the generic provider pipeline into ``db_dir`` (created if needed):
    download each source URL, transform, normalize, dedupe, sort. When the
    primary ``source_urls`` fail with ``DOWNLOAD_FAILED`` and the provider
    declares ``fallback_urls``, the primary downloads are cleared and the
    fallback source group is tried instead.

    Raises DatabaseError (exit 4): ``DB_ALREADY_EXISTS`` when a manifest is
    present and force is off (upstream: "Won't overwrite existing (use
    --force)"), ``DOWNLOAD_FAILED`` for a failed source download, and
    ``PROVIDER_EMPTY`` when the transform+dedupe leaves zero records.
    """
    if manifest_path(db_dir).is_file() and not force:
        raise DatabaseError(
            f"won't overwrite existing database {provider.name} (use --force)",
            code="DB_ALREADY_EXISTS",
            context={"db": provider.name},
        )
    with staged_database(db_dir) as build_dir:
        if manifest_path(db_dir).is_file() and not force:
            raise DatabaseError(
                f"won't overwrite existing database {provider.name} (use --force)",
                code="DB_ALREADY_EXISTS",
                context={"db": provider.name},
            )
        with TemporaryDirectory(dir=build_dir, prefix=".download.") as workdir_name:
            workdir = Path(workdir_name)
            used_urls = provider.source_urls
            used_transform = provider.transform
            used_dbtype = provider.dbtype
            try:
                for url in used_urls:
                    download_file(url, workdir / url_basename(url))
            except DatabaseError as primary_error:
                if primary_error.code != "DOWNLOAD_FAILED" or not provider.fallback_urls:
                    raise
                note(
                    quiet,
                    f"primary download failed for {provider.name}: {primary_error};"
                    " trying fallback source(s)",
                )
                for entry in workdir.iterdir():
                    if entry.is_dir():
                        shutil.rmtree(entry)
                    else:
                        entry.unlink()
                used_urls = provider.fallback_urls
                used_transform = provider.fallback_transform or provider.transform
                used_dbtype = provider.fallback_dbtype or provider.dbtype
                for url in used_urls:
                    download_file(url, workdir / url_basename(url))
            insecure = insecure_source_urls(used_urls)
            if insecure:
                security_note(
                    f"plain HTTP source(s), no transport integrity: {', '.join(insecure)}"
                )
            note(quiet, f"downloaded {len(used_urls)} source file(s)")
            records = tuple(
                _normalize_record(record, used_dbtype) for record in used_transform(workdir)
            )
            if provider.finalize is not None:
                provider.finalize(workdir, build_dir)
        kept, dropped = _dedupe(records, dedupe=provider.dedupe)
        note(quiet, f"read {len(records)} records from {provider.name}")
        note(quiet, f"dropped {dropped} duplicate sequence(s), kept {len(kept)}")
        if not kept:
            raise DatabaseError(
                f"provider {provider.name} yielded no records",
                code="PROVIDER_EMPTY",
                context={"db": provider.name},
            )
        validate_records(kept)
        gene_ids = frozenset(record.gene for record in kept)
        typing_source = provider.typing
        if typing_source is None and (build_dir / "typing.json").is_file():
            typing_source = build_dir / "typing.json"
        floors_file = build_dir / "floors.json"
        screen_file = build_dir / "screen.json"
        typing_schema = validate_gene_sidecars(
            gene_ids,
            typing=typing_source,
            floors=floors_file if floors_file.is_file() else None,
            screen=screen_file if screen_file.is_file() else None,
        )
        if typing_source is not None:
            destination = build_dir / "typing.json"
            if typing_source != destination:
                shutil.copyfile(typing_source, destination)
        write_records(
            sorted(kept, key=lambda record: natural_key(record.gene)),
            build_dir / "records.jsonl",
        )
        return build_database(
            build_dir,
            name=provider.name,
            dbtype=used_dbtype,
            source_urls=used_urls,
            fetched_at=fetched_at,
            content_license=provider.license or "",
            content_note=provider.note or "",
            typing_schema=typing_schema,
            quiet=quiet,
            debug=debug,
        )
