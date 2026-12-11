from __future__ import annotations

from typing import Optional, Union

from deepchem_server.core.datastore import DiskDataStore, S3DataStore

# Concrete datastores the server can run with (see deepchem_server.settings).
AnyDataStore = Union[DiskDataStore, S3DataStore]

_DATASTORE: Optional[AnyDataStore] = None


def set_datastore(datastore: Optional[AnyDataStore]) -> None:
    """Set the global datastore instance.

    Parameters
    ----------
    datastore : DiskDataStore, S3DataStore or None
        The datastore instance to set as the global datastore, or None to reset.

    Returns
    -------
    None
    """
    global _DATASTORE
    _DATASTORE = datastore


def get_datastore() -> Optional[AnyDataStore]:
    """Get the current global datastore instance.

    Returns
    -------
    DiskDataStore, S3DataStore or None
        The current datastore instance, or None if no datastore has been set.
    """
    return _DATASTORE


def refresh() -> None:
    """Reset the global datastore to None.

    Returns
    -------
    None
    """
    set_datastore(None)
