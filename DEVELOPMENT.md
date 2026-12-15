# Development

Clone the repo and run `pip install -e .[test]` inside it.

### Testing
Run `pytest tests`.
The `crossmatcher`/`pg2hdf5` tests start a throwaway PostgreSQL server and need the q3c
extension; point `PG_BIN` at the PostgreSQL `bin` directory if `pg_config` does not find it.

### Releasing
The version comes from the git tag (the installed one is in `astrolibpy.__version__`).
To release, e.g., 0.1.2:
```
git tag -a v0.1.2 -m "astrolibpy 0.1.2" && git push origin v0.1.2
rm -rf dist && uv build
uvx twine upload dist/*
```
