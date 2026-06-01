"""WSGI entry point for production servers (e.g. ``gunicorn backend:app``).

The package is installed into the environment, so no sys.path manipulation is
needed. ``application`` is the WSGI callable that mod_wsgi / gunicorn imports.
"""

from backend import app as application  # noqa: F401 -- WSGI entry point

if __name__ == "__main__":
    application.run()
