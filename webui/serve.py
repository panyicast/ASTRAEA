"""Local HTTP server for ASTRAEA (星槎纪年) 3D WebUI."""

from __future__ import annotations

import argparse
import functools
import http.server
import pathlib
import socketserver
import threading
import urllib.parse
import webbrowser


class ReusableThreadingTCPServer(socketserver.ThreadingTCPServer):
    allow_reuse_address = True
    daemon_threads = True


class NoCacheHTTPRequestHandler(http.server.SimpleHTTPRequestHandler):
    """Disable browser heuristic caching for code/data files while keeping textures cacheable."""

    timeout = 15
    _NO_CACHE_SUFFIXES = (".html", ".js", ".mjs", ".css", ".json")
    _BLOCKED_SUFFIXES = (".py", ".pyc", ".pyo", ".sh", ".bat", ".ps1")

    def _is_forbidden_path(self) -> bool:
        raw_path = urllib.parse.unquote(self.path.split("#", 1)[0].split("?", 1)[0]).replace("\\", "/")
        clean = raw_path.rstrip("/")
        parts = [p for p in clean.split("/") if p]
        for p in parts:
            if p.startswith(".") or ":" in p or p.endswith((".", " ")):
                return True
        if clean.lower().endswith(self._BLOCKED_SUFFIXES):
            return True
        return False

    def _is_resolved_path_forbidden(self) -> bool:
        if self._is_forbidden_path():
            return True
        translated = self.translate_path(self.path)
        try:
            root = pathlib.Path(self.directory).resolve(strict=False)
            resolved = pathlib.Path(translated).resolve(strict=False)
        except OSError:
            return True
        if not resolved.is_relative_to(root):
            return True
        rel_parts = resolved.relative_to(root).parts
        if any(part.startswith(".") or ":" in part or part.endswith((".", " ")) for part in rel_parts):
            return True
        if resolved.suffix.lower() in self._BLOCKED_SUFFIXES:
            return True
        return False

    def send_head(self):
        if self._is_resolved_path_forbidden():
            self.send_error(403, "Forbidden")
            return None
        return super().send_head()

    def do_GET(self) -> None:
        if self._is_resolved_path_forbidden():
            self.send_error(403, "Forbidden")
            return
        super().do_GET()

    def do_HEAD(self) -> None:
        if self._is_resolved_path_forbidden():
            self.send_error(403, "Forbidden")
            return
        super().do_HEAD()

    def list_directory(self, path: str):
        self.send_error(403, "Directory listing is disabled")
        return None

    def end_headers(self) -> None:
        self.send_header("X-Content-Type-Options", "nosniff")
        clean_path = self.path.split("#", 1)[0].split("?", 1)[0].lower()
        if clean_path in ("", "/") or clean_path.endswith(self._NO_CACHE_SUFFIXES):
            self.send_header("Cache-Control", "no-cache, no-store, must-revalidate")
            self.send_header("Pragma", "no-cache")
            self.send_header("Expires", "0")
        super().end_headers()


def main() -> None:
    parser = argparse.ArgumentParser(description="Serve ASTRAEA (星槎纪年) — Archival Spacecraft Trajectory Reconstruction & Ephemeris Atlas 3D WebUI.")
    parser.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8765, help="Bind port (default: 8765)")
    parser.add_argument("--no-browser", action="store_true", help="Do not auto-open browser")
    args = parser.parse_args()

    webui_dir = pathlib.Path(__file__).resolve().parent
    handler = functools.partial(NoCacheHTTPRequestHandler, directory=str(webui_dir))
    browser_host = "127.0.0.1" if args.host in ("0.0.0.0", "::") else args.host
    url = f"http://{browser_host}:{args.port}/"
    with ReusableThreadingTCPServer((args.host, args.port), handler) as httpd:
        print(f"Serving ASTRAEA (星槎纪年) 3D WebUI at {url} (dir: {webui_dir})")
        print("Press Ctrl+C to stop.")
        if not args.no_browser:
            threading.Timer(0.25, webbrowser.open, args=(url,)).start()
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nServer stopped.")


if __name__ == "__main__":
    main()
