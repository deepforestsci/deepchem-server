import os

import boto3
import deepchem as dc
from moto import mock_aws
import numpy as np
import pandas as pd
from PIL import Image
import pytest

from deepchem_server.core import cards
from deepchem_server.core.common.cards import DataCard, ModelCard
from deepchem_server.core.datastore import S3DataStore


BUCKET = "test-bucket"
ASSETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'assets')


@pytest.fixture
def s3_client():
    with mock_aws():
        client = boto3.client("s3", region_name="us-east-1")
        client.create_bucket(Bucket=BUCKET)
        yield client


@pytest.fixture
def s3_datastore(s3_client):
    return S3DataStore('test', 'user', BUCKET, s3_client=s3_client)


@pytest.fixture
def alternate_s3_datastore(s3_client):
    return S3DataStore('alternate-test', 'alternate-user', BUCKET, s3_client=s3_client)


@pytest.fixture
def tmp_csv(tmp_path):
    path = tmp_path / "temp.csv"
    pd.DataFrame({'col': [1, 2, 3, 4, 5]}).to_csv(path, index=False)
    return str(path)


def _csv_card():
    return DataCard(address='', file_type='csv', data_type='pandas.DataFrame', description='df')


def test_requires_bucket(s3_client):
    with pytest.raises(ValueError):
        S3DataStore('test', 'user', '', s3_client=s3_client)


def test_storage_loc_prefix(s3_client):
    ds = S3DataStore('test', 'user', BUCKET, prefix='deploy1', s3_client=s3_client)
    assert ds.storage_loc == 'deploy1/test/user/'
    assert ds.address_prefix == 'test/user/'


def test_upload_from_memory_and_get(s3_datastore, s3_client):
    df = pd.DataFrame({"foo": [1, 2], "bar": [3, 4]})
    address = s3_datastore.upload_data_from_memory(df, "test.csv", _csv_card())
    assert address == "deepchem://test/user/test.csv"
    keys = [o['Key'] for o in s3_client.list_objects_v2(Bucket=BUCKET)['Contents']]
    assert sorted(keys) == ['test/user/test.csv', 'test/user/test.csv.cdc']
    assert len(s3_datastore.get(address)) == 2
    card = s3_datastore.get_card(address)
    assert card.address == address
    assert card.shape == (2, 2)
    assert s3_datastore.get(address + '.cdc').file_type == 'csv'


def test_nested_upload(s3_datastore):
    df = pd.DataFrame({"foo": [1, 2], "bar": [3, 4]})
    address = s3_datastore.upload_data_from_memory(df, "nested dir/test.csv", _csv_card())
    assert address == "deepchem://test/user/nested dir/test.csv"
    assert len(s3_datastore.get(address)) == 2
    objects = s3_datastore._get_datastore_objects("")
    assert "nested dir/" in objects
    assert "nested dir/test.csv" in objects
    assert s3_datastore._get_datastore_objects("nested dir") == ["nested dir/test.csv", "nested dir/test.csv.cdc"]


def test_upload_data_get_and_sample(s3_datastore, tmp_path):
    path = tmp_path / "big.csv"
    pd.DataFrame({'col': range(300)}).to_csv(path, index=False)
    address = s3_datastore.upload_data('big.csv', str(path), _csv_card())
    assert len(s3_datastore.get(address)) == 300
    assert len(s3_datastore.get(address, fetch_sample=True)) == 100
    assert s3_datastore.get_card(address).shape == (300, 1)


def test_disk_dataset_in_memory(s3_datastore):
    X, y = np.random.rand(10, 10), np.random.rand(10)
    card = DataCard(address='', file_type='dir', data_type='dc.data.DiskDataset', description='ds')
    address = s3_datastore.upload_data_from_memory(dc.data.NumpyDataset(X, y), 'dataset', card)
    data = s3_datastore.get(address)
    assert isinstance(data, dc.data.DiskDataset)
    assert np.isclose(X, data.X).all()
    assert s3_datastore.get_card(address).shape is not None


def test_png_upload_get(s3_datastore, tmp_path):
    path = str(tmp_path / 'img.png')
    Image.new('RGB', (4, 4)).save(path)
    card = DataCard(address='', file_type='png', data_type='png')
    address = s3_datastore.upload_data('img.png', path, card)
    assert s3_datastore.get(address).size == (4, 4)


def test_xml_upload_get_delete(s3_datastore):
    path = os.path.join(ASSETS, 'sample.xml')
    address = s3_datastore.upload_data('sample.xml', path, DataCard(address='', file_type='xml',
                                                                    data_type='text/plain'))
    with open(path) as f:
        assert s3_datastore.get_data(address) == f.readlines()
    s3_datastore.delete_object(address, kind='data')
    assert not s3_datastore.exists(address)
    with pytest.raises(FileNotFoundError):
        s3_datastore.get_data(address)


def test_file_size(s3_datastore, tmp_csv):
    address = s3_datastore.upload_data('t.csv', tmp_csv, _csv_card())
    assert s3_datastore.get_file_size(address) == os.path.getsize(tmp_csv)
    assert s3_datastore.get_object_size(address) == os.path.getsize(tmp_csv)


def test_exists(s3_datastore, tmp_csv):
    assert not s3_datastore.exists("deepchem://test/user/nope.csv")
    address = s3_datastore.upload_data("t.csv", tmp_csv, _csv_card())
    assert s3_datastore.exists(address)
    assert s3_datastore.exists(address + ".cdc")


def test_list_data(s3_datastore, tmp_csv):
    s3_datastore.upload_data("t.csv", tmp_csv, _csv_card())
    listing = s3_datastore.list_data()
    assert "deepchem://test/user/t.csv" in listing.split('\n')
    assert "deepchem://test/user/t.csv.cdc" in listing.split('\n')


def test_download_file_and_dir(s3_datastore, tmp_csv, tmp_path):
    address = s3_datastore.upload_data("t.csv", tmp_csv, _csv_card())
    out = str(tmp_path / "out.csv")
    s3_datastore.download_object(address, out)
    assert open(out).read() == open(tmp_csv).read()

    X, y = np.random.rand(5, 3), np.random.rand(5)
    card = DataCard(address='', file_type='dir', data_type='dc.data.DiskDataset')
    dir_address = s3_datastore.upload_data_from_memory(dc.data.NumpyDataset(X, y), 'ds', card)
    out_dir = str(tmp_path / "out_dir")
    s3_datastore.download_object(dir_address, out_dir)
    assert np.isclose(dc.data.DiskDataset(out_dir).X, X).all()
    assert os.path.isdir(s3_datastore.get_dir(dir_address))
    with pytest.raises(FileNotFoundError):
        s3_datastore.get_dir("deepchem://test/user/missing")
    with pytest.raises(ValueError):
        s3_datastore.download_object(address)


def test_dir_add_delete_move(s3_datastore, alternate_s3_datastore):
    s3_datastore.add_dir("d")
    assert "d/" in s3_datastore.list_data()
    with pytest.raises(ValueError):
        s3_datastore.add_dir("d")
    s3_datastore.move_object("deepchem://test/user/d", "deepchem://alternate-test/alternate-user/d",
                             alternate_s3_datastore)
    assert "d/" not in s3_datastore.list_data()
    assert "d/" in alternate_s3_datastore.list_data()
    alternate_s3_datastore.delete_object("deepchem://alternate-test/alternate-user/d", "dir")
    assert "d/" not in alternate_s3_datastore.list_data()


def test_move_and_copy_object(s3_datastore, alternate_s3_datastore, tmp_csv):
    address = s3_datastore.upload_data("t.csv", tmp_csv, _csv_card())
    dest = "deepchem://alternate-test/alternate-user/sub/t.csv"
    s3_datastore.copy_object(address, dest, alternate_s3_datastore)
    assert s3_datastore.exists(address)
    assert alternate_s3_datastore.get_card(dest).address == dest
    with pytest.raises(FileExistsError):
        s3_datastore.copy_object(address, dest, alternate_s3_datastore)

    moved = "deepchem://test/user/moved.csv"
    s3_datastore.move_object(address, moved, s3_datastore)
    assert not s3_datastore.exists(address)
    assert not s3_datastore.exists(address + ".cdc")
    assert len(s3_datastore.get(moved)) == 5
    with pytest.raises(ValueError):
        s3_datastore.move_object(moved + ".cdc", "deepchem://test/user/x.csv", s3_datastore)
    with pytest.raises(ValueError):
        s3_datastore.move_object("deepchem://test/user/none.csv", "deepchem://test/user/x.csv", s3_datastore)


def test_upload_model_and_get(s3_datastore):
    from sklearn.ensemble import RandomForestRegressor
    card = cards.ModelCard(address='', model_type='random_forest_regressor', train_dataset_address='', description='m')
    model = dc.models.SklearnModel(RandomForestRegressor())
    model.save()
    address = s3_datastore.upload_model('test upload model/model', model, card)
    assert address == "deepchem://test/user/test upload model/model"
    assert isinstance(s3_datastore.get_model(address), dc.models.Model)
    assert isinstance(s3_datastore.get(address, kind='model'), dc.models.Model)
    with pytest.raises(FileExistsError):
        s3_datastore.upload_model('test upload model/model', model, card)


def test_upload_model_from_memory(s3_datastore):
    names = ['checkpoint1.pt', 'config.yaml']
    files = [open(os.path.join(ASSETS, 'models/gcn', n), 'rb') for n in names]
    card = ModelCard(address='', train_dataset_address='', model_type='gcn')
    address = s3_datastore.upload_model_from_memory('nested/model', files, names, card)
    assert address == 'deepchem://test/user/nested/model'
    retrieved = s3_datastore.get_card(address, 'model')
    assert retrieved.model_type == 'gcn'
    assert retrieved.address == address
    assert s3_datastore.get_file_size(address) > 0


def test_prefix_and_project_isolation(s3_client, tmp_csv):
    a = S3DataStore('test', 'user', BUCKET, prefix='one', s3_client=s3_client)
    b = S3DataStore('test', 'user', BUCKET, prefix='two/', s3_client=s3_client)
    c = S3DataStore('test', 'other', BUCKET, prefix='one', s3_client=s3_client)
    address = a.upload_data("t.csv", tmp_csv, _csv_card())
    assert address == "deepchem://test/user/t.csv"
    assert a.exists(address)
    assert not b.exists(address)
    assert not c.exists(address)
    assert b.list_data() == ''
    keys = [o['Key'] for o in s3_client.list_objects_v2(Bucket=BUCKET)['Contents']]
    assert 'one/test/user/t.csv' in keys
