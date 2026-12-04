"""Tests for source-agnostic metadata handling."""

from datetime import datetime

import numpy as np
import pytest
import xarray as xr

from wavy import ncmod, utils

S3A = "L3/s3a/global_vavh_l3_rt_s3a_20220201T000000_20220201T030000_20220627T133409.nc"


def make_dataset():
    """Build the smallest dataset that mirrors the altimeter track layout."""
    time = np.array(
        ["2026-01-01T00:00", "2026-01-01T01:00", "2026-01-01T02:00"],
        dtype="datetime64[ns]",
    )
    return xr.Dataset(
        {
            "VAVH": (
                "time",
                np.array([1.0, 2.0, 3.0]),
                {
                    "standard_name": "sea_surface_wave_significant_height",
                    "units": "m",
                },
            ),
            "WIND_SPEED": (
                "time",
                np.array([4.0, 5.0, 6.0]),
                {"standard_name": "wind_speed", "units": "m s-1"},
            ),
        },
        coords={
            "time": ("time", time, {"standard_name": "time"}),
            "longitude": (
                "time",
                np.array([10.0, 11.0, 12.0]),
                {"standard_name": "longitude"},
            ),
            "latitude": (
                "time",
                np.array([50.0, 51.0, 52.0]),
                {"standard_name": "latitude"},
            ),
        },
        attrs={"title": "test store", "Conventions": "CF-1.6"},
    )


def test_ncdumpMeta_local_netcdf(test_data):
    meta = ncmod.ncdumpMeta(str(test_data / S3A))
    assert "global" in meta
    assert meta["global"]["Conventions"].startswith("CF")
    assert meta["VAVH"]["standard_name"] == "sea_surface_wave_significant_height"
    assert meta["VAVH"]["units"] == "m"
    assert "_FillValue" in meta["VAVH"]


def test_open_any_local_netcdf(test_data):
    with ncmod.open_any(
        str(test_data / S3A), decode_cf=False, create_default_indexes=False
    ) as ds:
        assert "VAVH" in ds.variables
        assert ds["VAVH"].attrs["units"] == "m"


def test_ncdumpMeta_zarr(tmp_path):
    pytest.importorskip("zarr")
    make_dataset().to_zarr(tmp_path / "series.zarr")
    meta = ncmod.ncdumpMeta(str(tmp_path / "series.zarr"))
    assert meta["VAVH"]["units"] == "m"
    assert meta["global"]["title"] == "test store"


def test_ncdumpMeta_hdf5(tmp_path):
    pytest.importorskip("h5netcdf")
    path = tmp_path / "series.h5"
    make_dataset().to_netcdf(path, engine="h5netcdf")
    meta = ncmod.ncdumpMeta(str(path))
    assert meta["VAVH"]["units"] == "m"


def test_ncdumpMeta_ncml(tmp_path, test_data):
    target = (test_data / S3A).resolve()
    catalog = tmp_path / "catalog.ncml"
    catalog.write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<netcdf xmlns="http://www.unidata.ucar.edu/namespaces/netcdf/ncml-2.2">\n'
        f'  <netcdf location="{target}"/>\n'
        "</netcdf>\n",
        encoding="utf-8",
    )
    meta = ncmod.ncdumpMeta(str(catalog))
    assert meta["VAVH"]["units"] == "m"
    assert meta["global"]["Conventions"].startswith("CF")
    assert ncmod.check_if_ncfile_accessible(str(catalog)) is True


def test_check_if_ncfile_accessible_local(test_data):
    path = str(test_data / S3A)
    assert ncmod.check_if_ncfile_accessible(path) is True
    assert ncmod.check_if_ncfile_accessible(path + ".missing") is False


@pytest.mark.parametrize(
    "path,expected",
    [
        ("/data/a.nc", True),
        ("/data/a.nc4", True),
        ("/data/a.zarr", True),
        ("x3d+https://example/store", True),
        ("https://example/thredds/dodsC/a.nc", True),
        ("/data/a.csv", False),
    ],
)
def test_is_metadata_source(path, expected):
    assert ncmod.is_metadata_source(path) is expected


def test_open_any_x3d_uses_backend(monkeypatch):
    seen = {}

    def fake_open_dataset(path, **kwargs):
        seen["path"] = path
        seen["kwargs"] = kwargs
        return xr.Dataset()

    monkeypatch.setattr(ncmod.xr, "open_dataset", fake_open_dataset)
    monkeypatch.setattr(ncmod.xr.backends, "list_engines", lambda: {"x3d": object()})
    with ncmod.open_any(
        "x3d+https://example/store",
        decode_cf=False,
        create_default_indexes=False,
    ):
        pass
    assert seen["path"] == "x3d+https://example/store"
    assert seen["kwargs"]["engine"] == "x3d"
    assert seen["kwargs"]["decode_cf"] is False


def test_open_any_x3d_missing_backend(monkeypatch):
    monkeypatch.setattr(ncmod.xr.backends, "list_engines", dict)
    with pytest.raises(ImportError, match="wavyopen\\[x3d\\]"):
        ncmod.open_any("x3d+https://example/store")


def test_get_pathtofile_local(test_data):
    path = str(test_data / S3A)
    assert utils.get_pathtofile(path, [], {}, datetime(2022, 2, 1)) == path


def test_get_pathtofile_zarr(tmp_path):
    pytest.importorskip("zarr")
    store = tmp_path / "series.zarr"
    make_dataset().to_zarr(store)
    assert utils.is_single_source(str(store))
    assert utils.get_pathtofile(str(store), [], {}, datetime(2026, 1, 1)) == str(store)


def test_read_x3d_cmems_L3_NRT(monkeypatch):
    from wavy import satellite_readers as sr

    source = make_dataset()
    meta = {
        "VAVH": {"standard_name": "sea_surface_wave_significant_height"},
        "WIND_SPEED": {"standard_name": "wind_speed"},
        "longitude": {"standard_name": "longitude"},
        "latitude": {"standard_name": "latitude"},
        "time": {"standard_name": "time"},
        "global": {},
    }
    monkeypatch.setattr(sr, "ncdumpMeta", lambda path: meta)
    monkeypatch.setattr(sr.xr, "open_dataset", lambda *args, **kwargs: source)

    result = sr.read_x3d_cmems_L3_NRT(
        pathlst=["x3d+https://example/store"],
        sd=datetime(2026, 1, 1, 0),
        ed=datetime(2026, 1, 1, 2),
        twin=0,
        varalias=["Hs", "U"],
        nID="x3d_cmems_L3_NRT",
    )

    assert result.sizes["time"] == 3
    assert {"VAVH", "WIND_SPEED", "longitude", "latitude"} <= set(result.data_vars)
