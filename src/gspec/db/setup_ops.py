"""Database setup use-case: bootstrap the datadir and rebuild BLAST indices.

``perform_setup`` is the behavior behind ``gspec db setup`` (CLI) and can be
called by an agent-facing layer without duplicating the pipeline: create a
missing datadir, materialize bundled databases that are not installed yet,
then rebuild the index for every discovered database. The returned
:class:`DbSetupDocument` is the machine-readable receipt (``gspec.dbsetup/1``)
emitted by ``db setup --json``.
"""

import shutil
from collections.abc import Sequence
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from gspec import paths
from gspec.db import core as db
from gspec.db.bundled import bundled_names, materialize_bundled
from gspec.db.core import validate_database_name
from gspec.db.txn import staged_database
from gspec.errors import DatabaseError, UsageError
from gspec.paths import manifest_path
from gspec.proctools import note


class DbSetupEntry(BaseModel, frozen=True):
    """One database that ``db setup`` indexed."""

    db: str
    records: int
    dbtype: Literal["nucl", "prot"]


class DbSetupDocument(BaseModel, frozen=True):
    """gspec.dbsetup/1 — the ``gspec db setup --json`` receipt."""

    model_config = ConfigDict(populate_by_name=True)

    schema_name: Literal["gspec.dbsetup/1"] = Field(default="gspec.dbsetup/1", alias="schema")
    datadir: str
    materialized: tuple[str, ...]
    fetched: tuple[str, ...]
    databases: tuple[DbSetupEntry, ...]
    #: Installed bundled databases re-materialized from the wheel (``--force``).
    refreshed: tuple[str, ...] = ()


def refresh_bundled(name: str, root: Path, *, quiet: bool = False) -> None:
    """Re-materialize an installed bundled database from the wheel.

    A code update never touches the datadir, so an installed bundle keeps the
    panel it was materialized from: a ``sen_sero`` installed from an older
    wheel keeps that formula table and those sidecars, however new the code
    is. This rebuilds the directory from the wheel's own copy — staged beside
    it and swapped in, the installed directory kept aside until the new one is
    published — and so is the way to pick up a new bundle snapshot under the
    same name. Sidecars edited in place are replaced with the wheel's; a
    sketch library of your own belongs outside the datadir and is named with
    ``--mash-library``.
    """
    root = root.resolve()
    target = root / name
    note(quiet, f"refreshing bundled database {name} from the wheel")
    # Stage through the shared per-database lock + atomic publish: a failed
    # refresh leaves the installed bundle untouched, and concurrent setup/
    # screen writers serialize on the same lock.
    # The composite's panels already live in the real datadir; only the
    # composite directory itself is being replaced. Materialize into a
    # scratch datadir, then move the completed directory into staging.
    with (
        staged_database(target) as build_dir,
        TemporaryDirectory(dir=target.parent, prefix=".gspec-refresh.") as tmp,
    ):
        scratch = Path(tmp)
        materialize_bundled(name, scratch, quiet=quiet, dependencies=False)
        completed = scratch / name
        for child in completed.iterdir():
            destination = build_dir / child.name
            if child.is_dir():
                shutil.copytree(child, destination)
            else:
                shutil.copy2(child, destination)


def perform_setup(
    datadir: Path | None,
    *,
    debug: bool = False,
    quiet: bool = False,
    bundles: bool = True,
    fetch: bool = True,
    refresh: bool = False,
    names: Sequence[str] | None = None,
) -> DbSetupDocument:
    """Bootstrap and index the datadir, returning the setup receipt.

    With no ``names``, every discovered database is set up: ``bundles``
    materializes wheel-shipped databases whose manifest is absent (an
    installed bundle is left untouched), then every database is reindexed in
    place. With ``names``, only those databases are touched: an installed
    name is reindexed, a missing bundled name is materialized first (unless
    ``bundles`` is false), and a missing provider name is fetched when
    ``fetch`` is true. A name that is none of those is a
    ``DATABASE_NOT_FOUND``. Progress goes to stderr through
    :func:`gspec.proctools.note` and is silenced by ``quiet``.

    ``refresh`` re-materializes installed bundled databases from the wheel
    (:func:`refresh_bundled`) instead of leaving them untouched — the way to
    pick up the panel a new gspec release ships under the same name. It applies
    to bundled databases only: naming an installed provider with it is a usage
    error (``db fetch -d NAME --force`` refreshes a provider).
    """
    root = paths.ensure_datadir(datadir)
    selected = list(names) if names else None
    materialized: list[str] = []
    fetched: list[str] = []
    refreshed: list[str] = []

    if selected is None:
        if bundles:
            for bundled_name in bundled_names():
                if not manifest_path(root / bundled_name).is_file():
                    materialize_bundled(bundled_name, root, quiet=quiet)
                    materialized.append(bundled_name)
                elif refresh:
                    refresh_bundled(bundled_name, root, quiet=quiet)
                    refreshed.append(bundled_name)
        fresh = frozenset(materialized) | frozenset(refreshed)
        infos = (
            db.list_databases(root, reindex=True, debug=debug, skip_reindex=fresh)
            if fresh
            else db.list_databases(root, reindex=True, debug=debug)
        )
    else:
        # Deduplicate while preserving the caller's order; validate every
        # name before any write so a typo cannot leave a partial setup.
        selected = list(dict.fromkeys(selected))
        for name in selected:
            validate_database_name(name)
        from gspec.db.ops import perform_fetch
        from gspec.providers import REGISTRY

        installed = {database.name for database in db.discover_databases(root)}
        bundled = set(bundled_names())
        providers = set(REGISTRY)
        unknown = [
            name
            for name in selected
            if name not in installed and name not in bundled and name not in providers
        ]
        if unknown:
            available = sorted(installed | bundled | providers)
            raise DatabaseError(
                f"unknown database: {unknown[0]} (available: {', '.join(available) or '(none)'})",
                code="DATABASE_NOT_FOUND",
                context={"db": unknown[0], "datadir": str(root)},
            )
        for name in selected:
            if name in installed:
                if refresh and name not in bundled:
                    raise UsageError(
                        f"--force refreshes bundled databases only: {name!r} is installed"
                        " from elsewhere (`db fetch -d NAME --force` refreshes a provider)",
                        code="USAGE_ERROR",
                        context={"db": name},
                    )
                if refresh and name in bundled:
                    refresh_bundled(name, root, quiet=quiet)
                    refreshed.append(name)
                continue
            if name in bundled and bundles:
                materialize_bundled(name, root, quiet=quiet)
                materialized.append(name)
                continue
            if name in providers:
                if not fetch:
                    raise DatabaseError(
                        f"database {name!r} is not installed; run: gspec db fetch -d {name}",
                        code="DATABASE_NOT_FOUND",
                        context={"db": name, "datadir": str(root)},
                    )
                for _receipt in perform_fetch(name, root, quiet=quiet, debug=debug):
                    pass
                fetched.append(name)
                continue
            raise DatabaseError(
                f"bundled database {name!r} is not installed (--no-bundles)",
                code="DATABASE_NOT_FOUND",
                context={"db": name, "datadir": str(root)},
            )
        fresh = frozenset(materialized) | frozenset(refreshed) | frozenset(fetched)
        infos = (
            db.list_databases(
                root,
                reindex=True,
                debug=debug,
                names=frozenset(selected),
                skip_reindex=fresh,
            )
            if fresh
            else db.list_databases(root, reindex=True, debug=debug, names=frozenset(selected))
        )
        indexed = {info.name for info in infos}
        # Composites have no sequence panel to index: their stages are
        # screened individually, so they are complete once installed.
        composite = {
            database.name
            for database in db.discover_databases(root)
            if database.kind == "composite"
        }
        missing = [name for name in selected if name not in indexed and name not in composite]
        if missing:
            raise DatabaseError(
                f"database {missing[0]!r} has no readable sequences file",
                code="DATABASE_NOT_FOUND",
                context={"db": missing[0], "datadir": str(root)},
            )

    for info in infos:
        note(quiet, f"indexed {info.name} ({info.n_sequences} sequences, {info.dbtype})")
    return DbSetupDocument(
        datadir=str(root),
        materialized=tuple(materialized),
        fetched=tuple(fetched),
        refreshed=tuple(refreshed),
        databases=tuple(
            DbSetupEntry(db=info.name, records=info.n_sequences, dbtype=info.dbtype)
            for info in infos
        ),
    )
