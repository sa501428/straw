#!/usr/bin/env python3
"""A v6-v9 file gives the same answers over HTTP as from disk, in few round trips."""
import http.server
import pathlib
import subprocess
import sys
import threading

straw, path = sys.argv[1], pathlib.Path(sys.argv[2])
data = path.read_bytes()
requests = []


class Handler(http.server.BaseHTTPRequestHandler):
    protocol_version = 'HTTP/1.1'

    def log_message(self, *args):
        pass

    def do_GET(self):
        first, last = map(int, self.headers['Range'].removeprefix('bytes=').split('-'))
        requests.append((first, last))
        body = data[first:last + 1]
        self.send_response(206 if body else 416)
        if body:
            self.send_header('Content-Range', f'bytes {first}-{first + len(body) - 1}/{len(data)}')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def query(source, kind, norm, first, second):
    done = subprocess.run([straw, kind, norm, source, first, second, 'BP', '2500000'],
                          capture_output=True, text=True, timeout=30)
    assert done.returncode == 0, done.stderr
    return done.stdout


server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), Handler)
server.daemon_threads = True
threading.Thread(target=server.serve_forever, daemon=True).start()
url = f'http://127.0.0.1:{server.server_port}/map.hic'
try:
    for kind in ('observed', 'oe', 'expected'):
        for norm in ('NONE', 'KR', 'VC'):
            for pair in (('1', '1'), ('1', '2'), ('X', '3')):
                local = query(str(path), kind, norm, *pair)
                requests.clear()
                assert query(url, kind, norm, *pair) == local, (kind, norm, pair)
                assert local, (kind, norm, pair)
                # The version, the header twice, the footer, normalizations, the matrix, vectors, a curve, blocks.
                assert len(requests) <= 14, (kind, norm, pair, requests)
finally:
    server.shutdown()
