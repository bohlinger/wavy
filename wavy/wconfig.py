import os
import yaml
import logging

from importlib.resources import files

logger = logging.getLogger(__name__)
import dotenv
import xdg

_config_file_overrides = {}
_config_dir_override = None


def set_config_file(name, path):
    """
    Override the resolved path for a named config file.

    Example:
        wavy.wconfig.set_config_file("satellite_cfg.yaml", "/path/to/satellite_cfg.yaml")
    """
    _config_file_overrides[name] = os.path.abspath(os.path.expanduser(str(path)))


def set_config_dir(path):
    """Override the base config directory used by ``load_or_default``."""
    global _config_dir_override
    _config_dir_override = os.path.abspath(os.path.expanduser(str(path)))


def clear_config_overrides():
    """Remove all programmatic config overrides."""
    _config_file_overrides.clear()
    global _config_dir_override
    _config_dir_override = None


def __get_confdir__():
    """
    Configuration directory is specified through:

    .env
    WAVY_CONFIG environment variable
    XDG configuration directory (wavy)
    """
    dotenv.load_dotenv(dotenv_path=dotenv.find_dotenv(usecwd=True))
    c = os.getenv("WAVY_CONFIG", None)
    if c is None:
        c = os.path.join(xdg.xdg_config_home(), "wavy")

        if not os.path.exists(c):
            c = None

    logger.debug("config directory: %s" % c)
    return c


def load_or_default(name):
    """
    Load the YAML configuration file from the current directory or use default. The approach is threefold and shown in order:

    1. check if env 'WAVY_CONFIG' is set or specified in .env
    2. check if a config folder exists using xdg
    3. fall back on default files within the package

    e.g.:

    .. code::

        c = load_or_default('model_cfg.yaml')

    """
    logging.debug("attempting to load: %s.." % name)

    override_file = _config_file_overrides.get(name)
    if override_file is not None:
        if not os.path.exists(override_file):
            raise FileNotFoundError(
                f"Programmatic config override for {name!r} does not exist: {override_file}"
            )
        with open(override_file, "r", encoding="utf-8") as s:
            return yaml.safe_load(s)

    confdir = (
        _config_dir_override if _config_dir_override is not None else __get_confdir__()
    )

    try:
        if confdir is not None:
            filestr = os.path.join(confdir, name)
        else:
            raise FileNotFoundError()
        with open(filestr, "r") as s:
            return yaml.safe_load(s)

    except FileNotFoundError:
        logging.debug("could not load from local directory, using default.")
        config_path = files().joinpath("config", name + ".default")
        with config_path.open("r", encoding="utf-8") as f:
            return yaml.safe_load(f)


# def load_minimal(name):
#    logging.debug('attempting to load: %s..' % name)
#
#    from pkg_resources import resource_stream
#    return yaml.safe_load(resource_stream(__name__,
#                          os.path.join('config', name + '.minimal')))


def load_minimal(name):
    logging.debug("attempting to load: %s.." % name)

    file_path = os.path.join(os.path.dirname(__file__), "config", f"{name}.minimal")

    try:
        with open(file_path, "r") as file:
            return yaml.safe_load(file)
    except FileNotFoundError:
        logging.error(f"File not found: {file_path}")
        print("try default")
        return None
    except yaml.YAMLError as e:
        logging.error(f"Error parsing YAML file: {file_path}, error: {e}")
        return None


def load_dir(name):
    resource_path = files().joinpath(f"{name}.py")
    return resource_path.open("rb")  # Open the file in binary mode
