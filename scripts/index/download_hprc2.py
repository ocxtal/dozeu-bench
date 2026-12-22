import concurrent.futures
import datetime
import hashlib
import json
import os
import subprocess
from pathlib import Path
import time
import urllib.request

DEST = Path(__file__).resolve().parents[2] / 'data/hprc-release2'
URL = 'https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/hprc-v2.1-mc-grch38.gfa.gz'
DEST.mkdir(parents=True, exist_ok=True)
name = URL.rsplit('/', 1)[1]
with urllib.request.urlopen(urllib.request.Request(URL, method='HEAD'), timeout=60) as response:
    headers = dict(response.headers)
size = int(headers['Content-Length'])
metadata = {'url': URL, 'retrieved_at_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'headers': headers}
(DEST / 'source.json').write_text(json.dumps(metadata, indent=2) + '\n')
partial = DEST / (name + '.part')
chunk_size = 128 * 1024 * 1024
completed_path = DEST / 'completed_chunks.json'
completed = set(json.loads(completed_path.read_text())) if completed_path.exists() else set()
fd = os.open(partial, os.O_CREAT | os.O_RDWR, 0o644)
os.ftruncate(fd, size)

def fetch(index):
    start = index * chunk_size
    end = min(size, start + chunk_size) - 1
    for attempt in range(6):
        try:
            request = urllib.request.Request(URL, headers={'Range': f'bytes={start}-{end}', 'If-Match': headers['ETag']})
            with urllib.request.urlopen(request, timeout=120) as response:
                if response.status != 206:
                    raise RuntimeError('Server did not honor range request')
                offset = start
                while block := response.read(4 * 1024 * 1024):
                    view = memoryview(block)
                    while view:
                        written = os.pwrite(fd, view, offset)
                        offset += written
                        view = view[written:]
                if offset != end + 1:
                    raise RuntimeError('Incomplete range response')
            return index
        except Exception:
            if attempt == 5:
                raise
            time.sleep(2 ** attempt)

try:
    count = (size + chunk_size - 1) // chunk_size
    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as pool:
        futures = [pool.submit(fetch, i) for i in range(count) if i not in completed]
        for future in concurrent.futures.as_completed(futures):
            completed.add(future.result())
            temporary = completed_path.with_suffix('.tmp')
            temporary.write_text(json.dumps(sorted(completed)))
            temporary.replace(completed_path)
            print(f'Downloaded {len(completed)}/{count} chunks ({100 * len(completed) / count:.1f}%)', flush=True)
    os.fsync(fd)
finally:
    os.close(fd)
partial.replace(DEST / name)
print('Download complete; calculating SHA256', flush=True)
digest = hashlib.sha256()
with (DEST / name).open('rb') as source:
    while block := source.read(16 * 1024 * 1024):
        digest.update(block)
(DEST / 'SHA256SUMS').write_text(f'{digest.hexdigest()}  {name}\n')
print('SHA256: ' + digest.hexdigest(), flush=True)
print('Checking gzip integrity', flush=True)
subprocess.run(['gzip', '-t', str(DEST / name)], check=True)
(DEST / 'COMPLETE').write_text('Download, SHA256 calculation and gzip integrity check completed.\n')
print('All checks complete', flush=True)
