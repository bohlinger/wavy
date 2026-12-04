Source types and metadata
=========================

wavy resolves metadata through one dispatcher in :mod:`wavy.ncmod`, so every
source type that xarray can open returns the same attribute dictionary. The
dictionary maps each variable name to its attributes and adds a ``global``
entry for the dataset attributes.

Supported source types
----------------------

.. list-table::
   :header-rows: 1

   * - Source
     - Example
     - Requirement
   * - Local netCDF
     - ``/data/file.nc``
     - netCDF-3 or netCDF-4
   * - OPeNDAP (THREDDS)
     - ``https://host/thredds/dodsC/...``
     - netCDF-C built with DAP support
   * - Zarr
     - ``/data/store.zarr``
     - ``zarr``
   * - netCDF-4-style HDF5
     - ``/data/file.h5``
     - ``h5netcdf``; generic HDF5 is not supported
   * - x3d store
     - ``x3d+https://rgw.met.no/<tenant>:<bucket>/<prefix>``
     - the ``x3d`` xarray backend
   * - NCML catalog
     - ``/data/catalog.ncml``
     - metadata is read from the first referenced file

Generic HDF5 files, meaning plain h5py groups without the netCDF data model,
are not supported. Convert them to netCDF-4 before use.

Metadata is read without CF decoding, so ``_FillValue``, ``scale_factor``, and
``units`` stay untouched. Conventions that decode times or apply scale factors
do not change the attribute dictionary.

Zarr stores are single sources. Pass the store path once and do not point wavy
at a directory of chunk files. A store path must end in ``.zarr`` or use a URL
scheme that the dispatcher recognises.

The x3d backend
---------------

The ``x3d+https://`` prefix selects the `x3d`_ xarray backend, which reads the
``waves.met.no`` Zarr store. The backend and the data location are separate:

- The **reader** is an optional package. It is not on PyPI, and the PyPI
  package named ``x3d`` is an unrelated Web3D project. Its Rust core is built
  with maturin, so install it from git with a Rust toolchain:

  .. code-block:: bash

     $ mamba create -n x3d -c conda-forge python rust maturin pip
     $ mamba activate x3d
     $ pip install "git+https://github.com/gauteh/x3d"

  The wavy ``environment.yml`` already includes ``rust``, ``maturin``, and a
  pinned x3d commit. For a pip-only wavy install use
  ``pip install "wavyopen[x3d]"``.

- The **data location** is a store URL. It belongs in the config file for the
  source, not in the package. For satellites it is ``src_tmplt`` under
  ``wavy_input`` in ``satellite_cfg.yaml``. Models and in-situ sources follow
  the same pattern in their own config files.

x3d stores are opened as one dataset. Use the store root, not the internal
``track.zarr`` or ``ts.zarr`` directory:

.. code-block:: python

   import xarray as xr

   ds = xr.open_dataset(
       "x3d+https://rgw.met.no/079d3efebae2494db2a13c49766989ab:altimeter/altimeter_s3a"
   )

The CMEMS L3 NRT altimeter series uses the ``x3d_cmems_L3_NRT`` entry in
``satellite_cfg.yaml``. The entry holds the store URL and the reader name.
Select one altimeter with ``name``:

.. code-block:: python

   from wavy.satellite_module import satellite_class

   sco = satellite_class(
       nID="x3d_cmems_L3_NRT",
       name="s3a",
       sd="2026-08-01",
       ed="2026-09-01",
   )
   sco = sco.populate()

The configuration template resolves to
``...:altimeter/altimeter_<name>``. A store is a single source, so ``populate``
uses it directly instead of scanning a directory.

.. _x3d: https://github.com/gauteh/x3d
