"""Cross-OS launcher for Damped Oscillator Laboratory v3.0 (Standalone Native & Web).

Works on Windows, macOS, Linux, ChromeOS, and serves mobile devices (Android/iOS) over LAN.
- Native desktop mode: uses pywebview (Edge WebView2 / WKWebView / WebKitGTK) if installed.
- Universal browser mode: uses Python's standard-library HTTP server with zero extra dependencies.
"""

from __future__ import annotations

import argparse
import functools
import http.server
import json
import socket
import sys
import threading
import webbrowser
from pathlib import Path
from typing import Any


def resolve_app_paths() -> tuple[Path, Path]:
    """Locate web/ and experiments/ cleanly for both source checkout and PyInstaller bundles."""
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        base = Path(sys._MEIPASS)  # type: ignore[attr-defined]
    else:
        here = Path(__file__).resolve()
        # Handle both repo root (run_app.py) and package path (src/dolab/_launcher.py)
        if (here.parent / "web").exists():
            base = here.parent
        else:
            base = here.parents[2]
    return base / "web", base / "experiments"


class LabRequestHandler(http.server.SimpleHTTPRequestHandler):
    """Serves the cross-OS PWA static files plus /api/health and /api/experiments."""

    def __init__(self, *args: Any, directory: str, experiments_dir: Path, **kwargs: Any) -> None:
        self._experiments_dir = experiments_dir
        super().__init__(*args, directory=directory, **kwargs)

    def do_GET(self) -> None:
        if self.path == "/api/health":
            payload = json.dumps({"status": "ok", "version": "3.0.0", "engine": "dolab-cross-os"}).encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)
            return

        if self.path == "/api/experiments":
            items: dict[str, Any] = {}
            if self._experiments_dir.exists():
                for p in sorted(self._experiments_dir.glob("*.json")):
                    try:
                        items[p.name] = json.loads(p.read_text(encoding="utf-8"))
                    except Exception:
                        continue
            payload = json.dumps(items).encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)
            return

        super().do_GET()

    def log_message(self, format: str, *args: Any) -> None:
        return


def find_free_port(host: str, preferred: int = 8080) -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        if preferred > 0:
            try:
                s.bind((host, preferred))
                return preferred
            except OSError:
                pass
        s.bind((host, 0))
        return int(s.getsockname()[1])


def start_server(host: str = "127.0.0.1", port: int = 8080) -> tuple[http.server.ThreadingHTTPServer, str]:
    web_dir, exp_dir = resolve_app_paths()
    if not (web_dir / "index.html").exists():
        raise FileNotFoundError(f"Missing web frontend at {web_dir / 'index.html'}")
    chosen_port = find_free_port(host, port)
    handler = functools.partial(LabRequestHandler, directory=str(web_dir), experiments_dir=exp_dir)
    server = http.server.ThreadingHTTPServer((host, chosen_port), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    display_host = "127.0.0.1" if host == "0.0.0.0" else host
    return server, f"http://{display_host}:{chosen_port}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Launch Damped Oscillator Laboratory (Cross-OS).")
    parser.add_argument("--host", default="127.0.0.1", help="Bind host (use 0.0.0.0 for LAN/mobile access)")
    parser.add_argument("--port", type=int, default=8080, help="Port number (0 = random free port)")
    parser.add_argument("--web-only", action="store_true", help="Open in system web browser instead of native window")
    parser.add_argument("--no-browser", action="store_true", help="Do not auto-open a browser (ideal for Codespaces/SSH)")
    args = parser.parse_args(argv)

    server, url = start_server(host=args.host, port=args.port)
    print(f"Damped Oscillator Laboratory v3.0 running at {url}")

    if not args.web_only and not args.no_browser:
        try:
            import webview  # type: ignore[import-not-found]

            webview.create_window(
                "Damped Oscillator Laboratory v3.0",
                url,
                width=1280,
                height=860,
                min_size=(420, 640),
            )
            webview.start()
            server.shutdown()
            return 0
        except Exception:
            pass

    if not args.no_browser:
        webbrowser.open(url)

    print("Press Ctrl+C to stop.")
    try:
        threading.Event().wait()
    except KeyboardInterrupt:
        print("\nShutting down cleanly...")
    finally:
        server.shutdown()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
