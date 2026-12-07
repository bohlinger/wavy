Overwriting config file settings from a script
==============================================

By default, wavy loads configuration files from ``WAVY_CONFIG`` (or ``.env``),
then from an XDG config directory, and finally from the package defaults
(``*.default``). You can override which files are used directly from Python
before creating any wavy objects.

Set an individual config file
-----------------------------

Use :func:`wavy.wconfig.set_config_file` to point a config name to a specific
file. Call this before importing or using classes that read that config.

.. code-block:: python

   import wavy.wconfig as wc

   wc.set_config_file(
       "satellite_cfg.yaml",
       "/path/to/your/satellite_cfg.yaml",
   )
   # Optional: override other configs as needed
   # wc.set_config_file("model_cfg.yaml", "/path/to/your/model_cfg.yaml")

   from wavy import sc

   sco = sc(
       nID="x3d_cmems_L3_NRT",
       name="s3a",
       sd="2026-11-20",
       ed="2026-11-22",
   ).populate()

Set a base config directory
---------------------------

Use :func:`wavy.wconfig.set_config_dir` to read all configs from a directory:

.. code-block:: python

   import wavy.wconfig as wc

   wc.set_config_dir("/path/to/your/config_dir")

   from wavy import sc

   sco = sc(nID="cmems_L3_NRT", name="s3a").populate()

Paths may be absolute or start with ``~``. If a programmatic override points to
a file that does not exist, wavy raises ``FileNotFoundError``.

Precedence
----------

Wavy resolves configs in this order:

1. Programmatic overrides set in code (``set_config_file``, ``set_config_dir``)
2. ``WAVY_CONFIG`` / ``.env``
3. XDG config directory
4. Package defaults (``*.default``)

Reset overrides with :func:`wavy.wconfig.clear_config_overrides` if you need the
default lookup again in the same process.
