"""Local HTTP server for ASTRAEA (星轨志) 3D WebUI."""

from __future__ import annotations

import argparse
import functools
import http.server
import pathlib
import socketserver
import webbrowser


class ReusableTCPServer(socketserver.TCPServer):
    allow_reuse_address = True


def main() -> None:
    parser = argparse.ArgumentParser(description="Serve ASTRAEA (星轨志) — Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas 3D WebUI.")
    parser.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8765, help="Bind port (default: 8765)")
    parser.add_argument("--no-browser", action="store_true", help="Do not auto-open browser")
    args = parser.parse_args()

    webui_dir = pathlib.Path(__file__).resolve().parent
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(webui_dir))
    url = f"http://{args.host}:{args.port}/"
    print(f"Serving ASTRAEA (星轨志) 3D WebUI at {url} (dir: {webui_dir})")
    print("Press Ctrl+C to stop.")
    if not args.no_browser:
        webbrowser.open(url)
    with ReusableTCPServer((args.host, args.port), handler) as httpd:
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nServer stopped.")


if __name__ == "__main__":
    main()
