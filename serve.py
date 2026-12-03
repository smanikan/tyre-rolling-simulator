"""Start the tyre app: serves the app folder on a free local port and opens the browser. Needs only Python 3."""
import http.server, socketserver, socket, threading, webbrowser, os, functools
here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "app")
s = socket.socket(); s.bind(("127.0.0.1", 0)); port = s.getsockname()[1]; s.close()
handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=here)
handler.log_message = lambda *a, **k: None
with socketserver.ThreadingTCPServer(("127.0.0.1", port), handler) as httpd:
    url = "http://127.0.0.1:%d/index.html" % port
    print("Tyre rolling simulator running at", url); print("Keep this window open. Close it (or press Ctrl+C) to stop the app.")
    threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try: httpd.serve_forever()
    except KeyboardInterrupt: pass
