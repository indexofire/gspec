"""Tests for the Wave B0 shared provider infrastructure (providers/common.py).

fetch_provider runs the generic abricate-get_db pipeline end to end offline:
a synthetic Provider with a file:// source URL exercises download -> transform
-> normalize -> dedupe -> sort -> records.jsonl -> build_database against the
pixi env's real makeblastdb/minimap2 (same pattern as test_dbbuild.py).

Private helpers (_download, _normalize_*, _dedupe) are covered through the
public API: basedpyright strict (reportPrivateUsage) blocks tests from
importing underscore members, the Wave A3 lesson."""

import hashlib
import json
import urllib.request
import zipfile
from collections.abc import Iterable
from http.client import HTTPMessage
from pathlib import Path
from typing import Literal, Self

import pytest

from gspec.errors import DatabaseError
from gspec.fasta import iter_fasta
from gspec.providers.common import Provider, fetch_provider
from gspec.records import Record, read_manifest, read_records

SYN = "synamr"
FETCHED_AT = "2026-09-17T12:00:00Z"

# 60 bp sequences (Wave A3 pinned minimap2 indexing 60-70 bp synthetic seqs).
SEQ_DUP = "ACGT" * 15
SEQ_NORM_RAW = "acgtACGT-nnN" * 5  # lowercase + non-AGCT junk on purpose
SEQ_NORM = "ACGTACGTNNNN" * 5
SEQ_PLAIN = "ACGTAG" * 10

UPSTREAM_FASTA = (
    f">zzz_dup first occurrence wins\n{SEQ_DUP}\n"
    f">aaa_dup duplicate sequence is dropped\n{SEQ_DUP}\n"
    f">mmm_norm junk letters get normalized\n{SEQ_NORM_RAW}\n"
    f">bbb_plain boring sequence\n{SEQ_PLAIN}\n"
)

PROT_FASTA = f">ppp_x\n{'MkvGly-28' * 6}\n>aaa_y\n{'MWVqea' * 8}\n"
SEQ_PROT_NORM = "MKVGLYXXX" * 6  # '-' '2' '8' -> X after uppercase

# Transform-order metadata: function classes arrive unsorted with whitespace runs.
FUNCTION: dict[str, tuple[str, ...]] = {
    "zzz_dup": ("zeta  class", "alpha"),  # sorted -> alpha first; '  ' -> '_'
    "bbb_plain": ("single",),
}


def syn_transform(workdir: Path) -> Iterable[Record]:
    """Load the downloaded upstream fasta and yield Records (db = SYN)."""
    for fasta in iter_fasta(workdir / "upstream.fa"):
        yield Record(
            db=SYN,
            gene=fasta.id,
            sequence=fasta.sequence,
            function=FUNCTION.get(fasta.id, ()),
        )


def empty_transform(workdir: Path) -> Iterable[Record]:
    """A provider transform that legitimately yields nothing."""
    return ()


def write_source(tmp_path: Path, content: str = UPSTREAM_FASTA) -> str:
    """Write an upstream fasta fixture into tmp_path and return its file:// URL."""
    source = tmp_path / "upstream.fa"
    source.write_text(content, encoding="utf-8")
    return source.as_uri()


def syn_provider(url: str, dbtype: Literal["nucl", "prot"] = "nucl") -> Provider:
    return Provider(
        name=SYN,
        description="synthetic Wave B0 test provider",
        vendor="Synthetica",
        source_urls=(url,),
        dbtype=dbtype,
        transform=syn_transform,
    )


def test_fetch_provider_runs_full_pipeline(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Given a synthetic file:// provider whose transform yields 4 records
    (one duplicate sequence, one junk-laden sequence, unsorted function
    classes, out-of-order genes), When fetched, Then every artifact is built,
    records are deduped-first-wins / normalized / sorted by gene, the manifest
    matches, the workdir is cleaned, and progress went to stderr only."""
    url = write_source(tmp_path)
    db_dir = tmp_path / "datadir" / SYN  # does not exist yet: fetch creates it
    manifest = fetch_provider(syn_provider(url), db_dir, fetched_at=FETCHED_AT, quiet=False)

    for name in (
        "records.jsonl",
        "sequences",
        "sequences.nin",
        "gspec-manifest.json",
    ):
        assert (db_dir / name).is_file(), name
    assert not (db_dir / "sequences.mmi").exists()

    assert manifest.name == SYN
    assert manifest.n_records == 3
    assert manifest.dbtype == "nucl"
    assert manifest.source_urls == (url,)
    assert manifest.fetched_at == FETCHED_AT
    assert read_manifest(db_dir / "gspec-manifest.json") == manifest

    records = tuple(read_records(db_dir / "records.jsonl"))
    assert [record.gene for record in records] == [
        "bbb_plain",
        "mmm_norm",
        "zzz_dup",
    ]
    by_gene = {record.gene: record for record in records}
    # duplicate SEQUENCE dropped and the FIRST (lexically larger!) one won
    assert "aaa_dup" not in by_gene
    assert by_gene["zzz_dup"].sequence == SEQ_DUP
    # function classes sorted, whitespace runs collapsed to single '_'
    assert by_gene["zzz_dup"].function == ("alpha", "zeta_class")
    # sequence uppercased, every non-AGCT letter -> N
    assert by_gene["mmm_norm"].sequence == SEQ_NORM
    assert all(record.db == SYN for record in records)

    # workdir cleaned: every entry left in db_dir is a built artifact file
    assert all(entry.is_file() for entry in db_dir.iterdir())

    captured = capsys.readouterr()
    assert captured.out == ""  # stdout purity
    assert "dropped 1 duplicate" in captured.err
    assert "kept 3" in captured.err


def test_fetch_provider_gene_sequence_dedupe_keeps_distinct_gene_aliases(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Given a provider opting into ``dedupe="gene_sequence"``, When its source
    repeats one sequence under different gene names (aliases) and once under
    the same gene name, Then the aliases survive and only the exact same-gene
    repeat is dropped."""
    url = write_source(
        tmp_path,
        f">zzz_alias first name\n{SEQ_DUP}\n"
        f">aaa_alias same sequence alias\n{SEQ_DUP}\n"
        f">aaa_alias repeated same gene\n{SEQ_DUP}\n",
    )
    provider = Provider(
        name=SYN,
        description="alias-preserving synthetic provider",
        vendor="Synthetica",
        source_urls=(url,),
        dbtype="nucl",
        transform=syn_transform,
        dedupe="gene_sequence",
    )
    db_dir = tmp_path / "aliases"
    manifest = fetch_provider(provider, db_dir, fetched_at=FETCHED_AT, quiet=False)
    assert manifest.n_records == 2
    assert [record.gene for record in read_records(db_dir / "records.jsonl")] == [
        "aaa_alias",
        "zzz_alias",
    ]
    captured = capsys.readouterr()
    assert "dropped 1 duplicate" in captured.err
    assert "kept 2" in captured.err


def test_fetch_provider_uses_fallback_when_primary_download_fails(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Given a provider whose primary URL fails and a fallback URL works,
    When fetched, Then the fallback transform/dbtype/URLs are used and the
    manifest records the fallback source URLs."""
    good_source = tmp_path / "fallback.fa"
    good_source.write_text(
        ">prota\nMKTAYIAKQRQISFVKDNGTMSFLKSHFSREVLKSFDENLMNEMKRRVAKQRSTQMFVAY\n",
        encoding="utf-8",
    )
    missing_url = (tmp_path / "missing.fa").as_uri()
    fallback_url = good_source.as_uri()

    def fallback_transform(workdir: Path) -> Iterable[Record]:
        for fasta in iter_fasta(workdir / "fallback.fa"):
            yield Record(db=SYN, gene=fasta.id, sequence=fasta.sequence)

    provider = Provider(
        name=SYN,
        description="fallback synthetic provider",
        vendor="Synthetica",
        source_urls=(missing_url,),
        dbtype="nucl",
        transform=syn_transform,
        fallback_urls=(fallback_url,),
        fallback_transform=fallback_transform,
        fallback_dbtype="prot",
    )
    db_dir = tmp_path / "fallback-db"
    manifest = fetch_provider(provider, db_dir, fetched_at=FETCHED_AT, quiet=False)
    assert manifest.dbtype == "prot"
    assert manifest.source_urls == (fallback_url,)
    assert manifest.n_records == 1
    (record,) = tuple(read_records(db_dir / "records.jsonl"))
    assert record.gene == "prota"
    captured = capsys.readouterr()
    assert "trying fallback source(s)" in captured.err


def test_fetch_provider_does_not_touch_fallback_when_primary_succeeds(tmp_path: Path) -> None:
    """Given a working primary URL and an unreachable fallback URL, When
    fetched, Then the primary source is used and its URLs land in the manifest."""
    url = write_source(tmp_path)
    provider = Provider(
        name=SYN,
        description="primary-first synthetic provider",
        vendor="Synthetica",
        source_urls=(url,),
        dbtype="nucl",
        transform=syn_transform,
        fallback_urls=((tmp_path / "missing-fallback.fa").as_uri(),),
    )
    manifest = fetch_provider(provider, tmp_path / "primary-db", fetched_at=FETCHED_AT)
    assert manifest.source_urls == (url,)
    assert manifest.n_records == 3


def test_fetch_provider_validates_and_records_declared_typing(tmp_path: Path) -> None:
    """Given a gene provider declaring a typing asset, When fetched, Then the
    asset is copied and its schema tag is stamped into the manifest; a typing
    reference to an unknown gene fails TYPING_UNKNOWN_GENE before publishing."""
    import json

    from gspec.errors import DatabaseError as DbError

    url = write_source(tmp_path)
    typing = tmp_path / "typing.json"
    typing.write_text(
        json.dumps(
            {
                "schema": "gspec.typing/2",
                "schemes": [
                    {
                        "name": "panel",
                        "cutoff": 0.5,
                        "ambiguity_margin": 0.0,
                        "fallback": "untypeable",
                        "rules": [
                            {
                                "model": "weighted_genes",
                                "phenotype": "hit",
                                "weights": {"bbb_plain": 1.0},
                                "identity_floor": 80.0,
                            }
                        ],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    provider = Provider(
        name=SYN,
        description="typed synthetic",
        vendor="Synthetica",
        source_urls=(url,),
        dbtype="nucl",
        transform=syn_transform,
        typing=typing,
        note="synthetic provenance note",
    )
    manifest = fetch_provider(provider, tmp_path / "typed", fetched_at=FETCHED_AT)
    assert manifest.typing_schema == "gspec.typing/2"
    assert manifest.note == "synthetic provenance note"
    assert (tmp_path / "typed" / "typing.json").is_file()

    typing.write_text(
        json.dumps(
            {
                "schema": "gspec.typing/2",
                "schemes": [
                    {
                        "name": "panel",
                        "cutoff": 0.5,
                        "ambiguity_margin": 0.0,
                        "fallback": "untypeable",
                        "rules": [
                            {
                                "model": "weighted_genes",
                                "phenotype": "hit",
                                "weights": {"ghost": 1.0},
                                "identity_floor": 80.0,
                            }
                        ],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(DbError) as bad:
        fetch_provider(provider, tmp_path / "bad_typed", fetched_at=FETCHED_AT)
    assert bad.value.code == "TYPING_UNKNOWN_GENE"
    assert not (tmp_path / "bad_typed" / "gspec-manifest.json").exists()


def test_fetch_provider_stamps_license_into_manifest(tmp_path: Path) -> None:
    """Given a provider pinning a content license, When fetched, Then the
    written manifest carries it; a provider without one omits the field
    entirely (pre-license manifests stay byte-identical)."""
    url = write_source(tmp_path)
    licensed = Provider(
        name=SYN,
        description="synthetic licensed provider",
        vendor="Synthetica",
        source_urls=(url,),
        dbtype="nucl",
        transform=syn_transform,
        license="CC BY-NC 4.0 (non-commercial)",
    )
    manifest = fetch_provider(licensed, tmp_path / "licensed", fetched_at=FETCHED_AT)
    assert manifest.license == "CC BY-NC 4.0 (non-commercial)"
    assert read_manifest(tmp_path / "licensed" / "gspec-manifest.json").license == (
        "CC BY-NC 4.0 (non-commercial)"
    )

    plain = fetch_provider(syn_provider(url), tmp_path / "plain", fetched_at=FETCHED_AT)
    assert plain.license is None
    assert "license" not in (tmp_path / "plain" / "gspec-manifest.json").read_text(encoding="utf-8")


def test_fetch_provider_refuses_overwrite_without_force(tmp_path: Path) -> None:
    """Given an already-built database, When fetched again without force,
    Then DB_ALREADY_EXISTS (exit 4) names the db — parity with upstream
    'Won't overwrite existing (use --force)'."""
    url = write_source(tmp_path)
    db_dir = tmp_path / SYN
    db_dir.mkdir()
    fetch_provider(syn_provider(url), db_dir, fetched_at=FETCHED_AT)
    with pytest.raises(DatabaseError) as excinfo:
        fetch_provider(syn_provider(url), db_dir, fetched_at=FETCHED_AT)
    error = excinfo.value
    assert error.code == "DB_ALREADY_EXISTS"
    assert error.exit_code == 4
    assert error.context == {"db": SYN}


def test_fetch_provider_force_rebuilds_existing_database(tmp_path: Path) -> None:
    """Given an already-built database, When fetched with force=True, Then the
    rebuild succeeds and the artifact set is complete again."""
    url = write_source(tmp_path)
    db_dir = tmp_path / SYN
    db_dir.mkdir()
    fetch_provider(syn_provider(url), db_dir, fetched_at=FETCHED_AT)
    manifest = fetch_provider(syn_provider(url), db_dir, fetched_at=FETCHED_AT, force=True)
    assert manifest.n_records == 3
    assert read_manifest(db_dir / "gspec-manifest.json") == manifest
    assert (db_dir / "sequences.nin").is_file()
    assert not (db_dir / "sequences.mmi").exists()


def test_fetch_provider_empty_transform_raises(tmp_path: Path) -> None:
    """Given a provider whose transform yields zero records, When fetched,
    Then PROVIDER_EMPTY (exit 4) fires and neither records.jsonl nor a
    manifest was written."""
    url = write_source(tmp_path)
    provider = Provider(
        name=SYN,
        description="synthetic empty provider",
        vendor="Synthetica",
        source_urls=(url,),
        dbtype="nucl",
        transform=empty_transform,
    )
    db_dir = tmp_path / SYN
    with pytest.raises(DatabaseError) as excinfo:
        fetch_provider(provider, db_dir, fetched_at=FETCHED_AT)
    error = excinfo.value
    assert error.code == "PROVIDER_EMPTY"
    assert error.exit_code == 4
    assert error.context == {"db": SYN}
    assert not (db_dir / "records.jsonl").exists()
    assert not (db_dir / "gspec-manifest.json").exists()


def test_fetch_provider_missing_source_raises_download_failed(
    tmp_path: Path,
) -> None:
    """Given a source URL that does not exist, When fetched, Then
    DOWNLOAD_FAILED (exit 4) carries the URL in context and the workdir is
    cleaned up (no directories left in db_dir)."""
    url = (tmp_path / "no-such-file.fa").as_uri()
    db_dir = tmp_path / SYN
    with pytest.raises(DatabaseError) as excinfo:
        fetch_provider(syn_provider(url), db_dir, fetched_at=FETCHED_AT)
    error = excinfo.value
    assert error.code == "DOWNLOAD_FAILED"
    assert error.exit_code == 4
    assert error.context == {"url": url}
    assert not (db_dir / "gspec-manifest.json").exists()
    # A failed first fetch is rolled back entirely; when the target exists,
    # only cleaned-up files may remain (no .part/workdir directories).
    assert not db_dir.exists() or all(entry.is_file() for entry in db_dir.iterdir())


def test_fetch_provider_prot_normalizes_to_x(
    tmp_path: Path,
) -> None:
    """Given a prot provider whose sequences carry lowercase and non-A-Z
    characters, When fetched, Then sequences are uppercased with non-A-Z ->
    X, a .pin index exists, and the manifest records dbtype prot."""
    url = write_source(tmp_path, PROT_FASTA)
    db_dir = tmp_path / SYN
    manifest = fetch_provider(syn_provider(url, dbtype="prot"), db_dir, fetched_at=FETCHED_AT)
    assert manifest.dbtype == "prot"
    assert (db_dir / "sequences.pin").is_file()
    assert not (db_dir / "sequences.mmi").exists()
    by_gene = {record.gene: record for record in read_records(db_dir / "records.jsonl")}
    assert by_gene["ppp_x"].sequence == SEQ_PROT_NORM


class _FakeResponse:
    """Minimal urlopen() result for the network-faked tests: read(size)
    hands out the payload, then b'' (EOF); context-manager shaped like the
    real addinfourl (the download loop uses ``with urlopen(...)``).
    ``read_error`` simulates a stall mid-body (raised on first read)."""

    def __init__(
        self,
        payload: bytes,
        read_error: Exception | None = None,
        headers: HTTPMessage | None = None,
    ) -> None:
        self._remaining = payload
        self._read_error = read_error
        self.headers = headers

    def read(self, size: int = -1) -> bytes:
        if self._read_error is not None:
            raise self._read_error
        take = len(self._remaining) if size < 0 else size
        data, self._remaining = self._remaining[:take], self._remaining[take:]
        return data

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *_exc: object) -> None:
        return None


def test_fetch_provider_sends_gspec_user_agent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a monkeypatched urlopen standing in for the network, When a
    provider is fetched, Then the outbound call receives a urllib Request
    whose User-Agent identifies gspec (mgc.ac.cn 403s 'Python-urllib' UAs
    specifically — Wave E diagnosis) and the pipeline still completes from
    the streamed body."""
    captured: dict[str, str] = {}

    def fake_urlopen(request: urllib.request.Request, timeout: float = -1) -> _FakeResponse:
        captured["url"] = request.full_url
        captured["ua"] = request.get_header("User-agent") or ""
        return _FakeResponse(UPSTREAM_FASTA.encode("utf-8"))

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    url = write_source(tmp_path)
    manifest = fetch_provider(syn_provider(url), tmp_path / SYN, fetched_at=FETCHED_AT)

    assert manifest.n_records == 3  # the fake body fed the whole pipeline
    assert captured["url"] == url
    assert "gspec/" in captured["ua"]


def test_fetch_provider_bounds_urlopen_timeout(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a monkeypatched urlopen standing in for the network, When a
    provider is fetched, Then urlopen receives timeout=60 — an unbounded
    fetch would hang `gspec db fetch` forever on a stalled connection
    (review finding H1; the fake's -1 default makes a missing kwarg fail)."""
    captured: dict[str, float] = {}

    def fake_urlopen(request: urllib.request.Request, timeout: float = -1) -> _FakeResponse:
        captured["timeout"] = timeout
        return _FakeResponse(UPSTREAM_FASTA.encode("utf-8"))

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    url = write_source(tmp_path)
    manifest = fetch_provider(syn_provider(url), tmp_path / SYN, fetched_at=FETCHED_AT)

    assert manifest.n_records == 3  # the fake body fed the whole pipeline
    assert captured["timeout"] == 60


def test_fetch_provider_stalled_download_raises_download_failed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a download whose body stalls — read() raises socket.timeout
    (alias of TimeoutError, an OSError subclass), When fetched, Then the
    existing DOWNLOAD_FAILED mapping catches it: DatabaseError with the URL
    in context, exit code 4, and no partial artifacts left behind."""
    stalled = _FakeResponse(b"", read_error=TimeoutError("timed out"))

    def fake_urlopen(request: urllib.request.Request, timeout: float = -1) -> _FakeResponse:
        return stalled

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    url = write_source(tmp_path)
    db_dir = tmp_path / SYN
    with pytest.raises(DatabaseError) as excinfo:
        fetch_provider(syn_provider(url), db_dir, fetched_at=FETCHED_AT)
    error = excinfo.value
    assert error.code == "DOWNLOAD_FAILED"
    assert error.exit_code == 4
    assert error.context == {"url": url}
    assert not (db_dir / "gspec-manifest.json").exists()
    # The failed first fetch is rolled back; no partial target survives.
    assert not db_dir.exists() or all(entry.is_file() for entry in db_dir.iterdir())


def test_insecure_source_urls_flags_only_plain_http() -> None:
    """Given mixed source URLs, When screened, Then only plain HTTP is
    surfaced for the integrity warning."""
    from gspec.providers.common import insecure_source_urls

    assert insecure_source_urls(
        ("https://example.org/a.fa", "http://example.org/b.fa", "file:///tmp/c.fa")
    ) == ("http://example.org/b.fa",)


def test_download_file_rejects_an_oversized_body(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a body over the configured cap, When downloaded, Then
    DOWNLOAD_TOO_LARGE fires and no destination/.part file is left."""
    from gspec.providers.common import download_file

    def fake_urlopen(request: urllib.request.Request, timeout: float = -1) -> _FakeResponse:
        return _FakeResponse(b"x" * 20)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    monkeypatch.setattr("gspec.providers.common._MAX_DOWNLOAD_BYTES", 8)
    dest = tmp_path / "body.bin"

    with pytest.raises(DatabaseError) as excinfo:
        download_file("https://example.org/body.bin", dest)

    assert excinfo.value.code == "DOWNLOAD_TOO_LARGE"
    assert not dest.exists()
    assert not (tmp_path / ".body.bin.part").exists()


def test_download_file_solves_waf_proof_of_work_challenge(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a WAF安全助手 HTML body, When download_file runs, Then it finds
    the MD5 proof-of-work nonce, POSTs it to the challenge endpoint, retries
    with the issued cookie, and writes the actual payload."""
    from gspec.providers.common import download_file

    url = "https://www.mgc.ac.cn/VFs/Down/VFDB_setA_nt.fas.gz"
    payload = b"\x1f\x8b\x08\x00actual gzip payload"
    vid = "7721584958868796190"
    challenge = (
        "<!DOCTYPE html><html><head><title>WAF安全助手</title></head><body>"
        f'<input id="t" type="hidden" value="{vid},/challenge_path">'
        "<script>var submit_challenge = function () {};</script></body></html>"
    ).encode()
    requests: list[urllib.request.Request] = []

    def fake_urlopen(request: urllib.request.Request, timeout: float = -1) -> _FakeResponse:
        requests.append(request)
        if len(requests) == 1:
            headers = HTTPMessage()
            headers["Content-Type"] = "text/html; charset=UTF-8"
            return _FakeResponse(challenge, headers=headers)
        if len(requests) == 2:
            assert request.get_method() == "POST"
            assert request.full_url.startswith("https://www.mgc.ac.cn/challenge_path?ts=")
            data = request.data
            assert isinstance(data, bytes)
            posted = json.loads(data.decode("utf-8"))
            assert posted[0] == vid
            assert posted[2] == []
            assert hashlib.md5(f"{vid}_{posted[1]}".encode("ascii")).hexdigest().startswith("0000")
            headers = HTTPMessage()
            headers["Content-Type"] = "application/json"
            headers["Set-Cookie"] = "waf_session=abc123; Path=/; HttpOnly"
            return _FakeResponse(b'{"code":0,"data":"x"}', headers=headers)
        assert len(requests) == 3
        assert request.full_url == url
        assert request.get_header("Cookie") == "waf_session=abc123"
        headers = HTTPMessage()
        headers["Content-Type"] = "application/gzip"
        return _FakeResponse(payload, headers=headers)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    dest = tmp_path / "VFDB_setA_nt.fas.gz"

    download_file(url, dest)

    assert dest.read_bytes() == payload
    assert not (tmp_path / ".VFDB_setA_nt.fas.gz.part").exists()


def test_download_file_reports_malformed_waf_challenge_as_download_failed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given a challenge page with no hidden token, When downloaded, Then
    DOWNLOAD_FAILED names the challenge instead of letting HTML reach gzip."""
    from gspec.providers.common import download_file

    url = "https://www.mgc.ac.cn/VFs/Down/VFDB_setA_nt.fas.gz"
    body = "<title>WAF安全助手</title><script>submit_challenge</script>".encode()
    headers = HTTPMessage()
    headers["Content-Type"] = "text/html"

    def fake_urlopen(request: urllib.request.Request, timeout: float = -1) -> _FakeResponse:
        return _FakeResponse(body, headers=headers)

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    dest = tmp_path / "VFDB_setA_nt.fas.gz"

    with pytest.raises(DatabaseError) as excinfo:
        download_file(url, dest)

    error = excinfo.value
    assert error.code == "DOWNLOAD_FAILED"
    assert error.context == {"url": url, "challenge": "waf"}
    assert not dest.exists()
    assert not (tmp_path / ".VFDB_setA_nt.fas.gz.part").exists()


def test_safe_extractall_rejects_parent_escape(tmp_path: Path) -> None:
    """Given a ZIP member that escapes the destination, When extracted, Then
    ARCHIVE_INVALID fires before any file is written."""
    from gspec.providers.common import safe_extractall

    archive_path = tmp_path / "bad.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr("../escape.txt", "x")
    destination = tmp_path / "out"

    with zipfile.ZipFile(archive_path) as archive, pytest.raises(DatabaseError) as excinfo:
        safe_extractall(archive, destination)

    assert excinfo.value.code == "ARCHIVE_INVALID"
    assert not (tmp_path / "escape.txt").exists()


def test_safe_extractall_rejects_expanded_size(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Given an archive whose advertised uncompressed size exceeds the cap,
    When extracted, Then ARCHIVE_TOO_LARGE fires before extraction."""
    from gspec.providers import common

    monkeypatch.setattr(common, "_MAX_EXTRACTED_BYTES", 1)
    archive_path = tmp_path / "big.zip"
    with zipfile.ZipFile(archive_path, "w") as archive:
        archive.writestr("file.txt", "payload")

    with zipfile.ZipFile(archive_path) as archive, pytest.raises(DatabaseError) as excinfo:
        common.safe_extractall(archive, tmp_path / "out")

    assert excinfo.value.code == "ARCHIVE_TOO_LARGE"
