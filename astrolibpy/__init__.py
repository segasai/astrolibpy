from importlib.metadata import version as _version, PackageNotFoundError

try:
    __version__ = _version(__name__)  # set at build time from the git tag
except PackageNotFoundError:  # a source tree that is not pip installed
    __version__ = 'unknown'
