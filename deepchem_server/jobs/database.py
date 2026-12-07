"""SQLAlchemy engine and session helpers for the jobs database."""
from functools import lru_cache
from typing import Any, Dict

from sqlalchemy import create_engine
from sqlalchemy.engine import Engine
from sqlalchemy.orm import DeclarativeBase, Session, sessionmaker
from sqlalchemy.pool import StaticPool

from deepchem_server.settings import get_settings


class Base(DeclarativeBase):
    """Declarative base of all database models."""


@lru_cache(maxsize=1)
def get_engine() -> Engine:
    """
    Return the cached engine built from the settings.

    Returns
    -------
    Engine
        SQLAlchemy engine.
    """
    url = get_settings().sqlalchemy_url
    kwargs: Dict[str, Any] = {"pool_pre_ping": True}
    if url.startswith("sqlite"):
        kwargs["connect_args"] = {"check_same_thread": False}
        if url in ("sqlite://", "sqlite:///:memory:") or ":memory:" in url:
            kwargs["poolclass"] = StaticPool
    return create_engine(url, **kwargs)


def get_sessionmaker() -> "sessionmaker[Session]":
    """
    Return a session factory bound to the engine.

    Returns
    -------
    sessionmaker
        Factory creating SQLAlchemy sessions.
    """
    return sessionmaker(bind=get_engine(), expire_on_commit=False)


def init_db() -> None:
    """Create all tables if they do not exist."""
    from deepchem_server.jobs import models  # noqa: F401  (registers tables)
    Base.metadata.create_all(get_engine())


def reset_engine() -> None:
    """Dispose and clear the cached engine (used by tests)."""
    if get_engine.cache_info().currsize:
        get_engine().dispose()
    get_engine.cache_clear()
