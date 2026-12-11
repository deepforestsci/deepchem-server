import ast
import logging
import os
from typing import Dict, Optional

from deepchem_server.core import config
from deepchem_server.core.primitives.compute import ComputeWorkflow
from deepchem_server.core.common.config import AnyDataStore
from deepchem_server.core.datastore import DiskDataStore, S3DataStore
from deepchem_server.settings import get_settings


logger = logging.getLogger(__name__)

DATA_DIR = get_settings().data_dir


def _init_datastore(profile_name: str, project_name: str, backend: Optional[str] = None) -> AnyDataStore:
    """
    Function to initialise the datastore configured in the settings

    Parameters
    ----------
    profile_name: str
        Name of the Profile where the job is run
    project_name: str
        Name of the Project where the job is run
    backend: str, optional
        Datastore backend ("local" or "s3"). Defaults to the
        ``datastore_backend`` setting.
    """
    settings = get_settings()
    backend = backend or settings.datastore_backend
    if backend == 'local':
        datastore: AnyDataStore = DiskDataStore(profile_name=profile_name,
                                                project_name=project_name,
                                                basedir=settings.data_dir)
    elif backend == 's3':
        if not settings.s3_bucket:
            raise ValueError("DEEPCHEM_S3_BUCKET must be set for the s3 datastore backend")
        datastore = S3DataStore(profile_name=profile_name,
                                project_name=project_name,
                                bucket_name=settings.s3_bucket,
                                prefix=settings.s3_prefix,
                                region_name=settings.aws_region)
    else:
        raise NotImplementedError(f"{backend} backend not implemented")
    return datastore


def zipdir(path: str) -> str:
    """
    A helper method to zip a directory

    Parameters
    ----------
    path: str
        The path of the directory to be zipped

    Returns
    -------
    zip_path: str
        The path of the zipped directory
    
    Examples
    --------
    >>> from deepchem_server.utils import zipdir
    >>> zipdir("/path/to/directory")
    "/path/to/directory.zip"
    """
    import zipfile

    zip_path = path + ".zip"
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
        for root, dirs, files in os.walk(path):
            for file in files:
                file_path = os.path.join(root, file)
                zipf.write(file_path, arcname=os.path.relpath(file_path, os.path.dirname(path)))
    return zip_path


def run_job(profile_name: str, project_name: str, program: Dict, backend: Optional[str] = None):
    """
    Function to run jobs based on the submitted program

    Parameters
    ----------
    profile_name: str
        Name of the Profile where the job is run
    project_name: str
        Name of the Project where the job is run
    program: Dict
        Program dictionary containing program name and kwargs
    backend: str, optional
        Datastore backend (Default: ``datastore_backend`` setting)
    """
    logger.info("beginning")
    datastore: AnyDataStore = _init_datastore(profile_name=profile_name, project_name=project_name, backend=backend)
    config.set_datastore(datastore)  # type: ignore
    workflow = ComputeWorkflow(program)
    try:
        output = workflow.execute()
    except Exception as e:
        logger.error(f"Error executing workflow: {e}")
        raise e
    return output


def _upload_data(profile_name, project_name, datastore_filename, contents, data_card, backend=None):
    """
    A wrapper method to the server for creating DataStore object and using
    it to upload data files

    Parameters
    ----------
    profile_name: str
        Name of the Profile where the job is run
    project_name: str
        Name of the Project where the job is run
    datastore_filename: str
        The file name in which data is to be written in DataStore
    contents: object
        The filepath in disk or file object in memory from which
        data will be read for writing to datastore
    data_card: DataCard
        data card for the file
    """
    datastore = _init_datastore(profile_name=profile_name, project_name=project_name, backend=backend)
    import tempfile
    tempdir = tempfile.TemporaryDirectory()
    temppath = os.path.join(tempdir.name, datastore_filename.replace('/', '_'))
    with open(temppath, 'wb') as f:
        f.write(contents)
    dataset_address = datastore.upload_data(datastore_filename=datastore_filename, filename=temppath, card=data_card)
    return dataset_address


def _download_file(profile_name: str, project_name: str, file_name: str, backend=None) -> str:
    """
    A wrapper method used by the server to fetch objects from the datastore

    Parameters
    ----------
    profile_name: str
        Name of the Profile where the job is run
    project_name: str
        Name of the Project where the job is run
    file_name: str
        Name of the file to download
    backend: str, optional
        Datastore backend (Default: ``datastore_backend`` setting)

    Returns
    -------
    file_path: str
        The path of the downloaded object
    
    Examples
    --------
    >>> from deepchem_server.utils import _download_file
    >>> _download_file("test_profile", "test_project", "test_file.csv")
    "/path/to/test_file.csv"
    """
    datastore = _init_datastore(profile_name=profile_name, project_name=project_name, backend=backend)
    if isinstance(datastore, DiskDataStore):
        storage_loc = datastore.storage_loc
        file_path = os.path.join(storage_loc, file_name)
    else:
        import tempfile
        address = f"deepchem://{profile_name}/{project_name}/{file_name}"
        file_path = os.path.join(tempfile.mkdtemp(), os.path.basename(file_name.rstrip('/')))
        datastore.download_object(address, file_path)
    if os.path.isdir(file_path):
        return zipdir(file_path)
    return file_path


def parse_boolean_none_values_from_kwargs(kwargs: Dict) -> Dict:
    """
    Parse boolean values from kwargs and convert 'None' to None.

    Parameters
    ----------
    kwargs : Dict
        Dictionary of values to be parsed.

    Returns
    -------
    Dict
        Dictionary with boolean values and None where applicable.
    """
    parsed_kwargs: Dict = {}
    for key, value in kwargs.items():
        if isinstance(value, str):
            if value.lower() == "true":
                parsed_kwargs[key] = True
            elif value.lower() == "false":
                parsed_kwargs[key] = False
            elif value.lower() == "none":
                parsed_kwargs[key] = None
            else:
                parsed_kwargs[key] = value
        else:
            parsed_kwargs[key] = value
    return parsed_kwargs


def parse_dict_with_datatypes(dict_to_parse):
    """
    Parses a dictionary with string values and returns a new dictionary with
    the same keys but with the values converted to their corresponding datatypes.

    Parameters
    ----------
    dict_to_parse: dict
        The dictionary to parse.

    Returns
    -------
    parsed_dict: dict
        A new dictionary with the same keys as the input dictionary but with
        the values converted to their corresponding datatypes.
    """
    parsed_dict = {}
    if dict_to_parse is None:
        return parsed_dict

    for key, value in dict_to_parse.items():
        # Check if the value is a non-empty string
        parsed_value = value
        if isinstance(value, str):
            # Evaluate the string using ast.literal_eval(). Throws ValueError and SyntaxError on failure
            if value.lower() == "true":
                parsed_value = True
            elif value.lower() == "false":
                parsed_value = False
            elif value.lower() == "none":
                parsed_value = None
            elif value and len(value) < 10000:
                parsed_value = ast.literal_eval(value)
        parsed_dict[key] = parsed_value
    return parsed_dict
