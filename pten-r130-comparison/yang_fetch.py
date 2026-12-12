"""Fetch only the six requested members from the official Zenodo ZIP."""
import concurrent.futures
import io
from pathlib import Path
import shutil
import struct
import time
import urllib.request
import zipfile

URL = 'https://zenodo.org/records/15023200/files/MD%20trajectories.zip'
SIZE = 4307634902
ROOT = Path(__file__).resolve().parent / 'yang-md'


class Remote(io.RawIOBase):
    def __init__(self):
        self.pos = 0
        self.buffer = b''
        self.offset = -1

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, SIZE)[whence] + offset
        return self.pos

    def read(self, n=-1):
        n = SIZE-self.pos if n < 0 else min(n, SIZE-self.pos)
        if n <= 0:
            return b''
        parts = []
        while n:
            if not self.offset <= self.pos < self.offset + len(self.buffer):
                size = max(n, 8 * 1024 * 1024) if n >= 1024 * 1024 else n
                end = min(self.pos + size, SIZE) - 1
                self.buffer = block(self.pos, end)
                self.offset = self.pos
                assert len(self.buffer) == end - self.offset + 1
            index = self.pos - self.offset
            data = self.buffer[index:index+n]
            parts.append(data)
            n -= len(data)
            self.pos += len(data)
        return b''.join(parts)


def block(start, end):
    for attempt in range(3):
        url = URL if attempt == 0 else 'https://zenodo.org/api/records/15023200/files/MD%20trajectories.zip/content'
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={
                'Range': f'bytes={start}-{end}', 'Accept-Encoding': 'identity'}), timeout=55) as stream:
                assert stream.status == 206 and stream.headers['Content-Range'] == f'bytes {start}-{end}/{SIZE}'
                result = stream.read()
            assert len(result) == end-start+1
            return result
        except (OSError, AssertionError):
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def fetch(name):
    target = ROOT / name
    if target.exists():
        return
    print('Downloading', name, flush=True)
    partial = target.with_suffix('.whole.part')
    with Remote() as remote, zipfile.ZipFile(remote) as archive:
        info = archive.getinfo(name)
        offset = info.header_offset
        header = block(offset, offset+29)
        assert header[:4] == b'PK\x03\x04'
        namesize, extrasize = struct.unpack_from('<HH', header, 26)
        start = offset + 30 + namesize + extrasize
        end = start + info.compress_size - 1
        import zlib
        stream = zlib.decompressobj(-15)
        crc = count = 0
        with urllib.request.urlopen(urllib.request.Request(URL, headers={
            'Range': f'bytes={start}-{end}', 'Accept-Encoding': 'identity'}), timeout=90) as response, partial.open('wb') as dest:
            assert response.status == 206 and response.headers['Content-Range'] == f'bytes {start}-{end}/{SIZE}'
            while data := response.read(1024*1024):
                raw = stream.decompress(data)
                dest.write(raw)
                crc = zlib.crc32(raw, crc)
                count += len(raw)
        assert stream.eof and crc == info.CRC and count == info.file_size
    partial.replace(target)
    print('Verified ZIP member', name, target.stat().st_size, flush=True)


if __name__ == '__main__':
    ROOT.mkdir(exist_ok=True)
    names = ['mdpfiles.zip'] + [f'{v}-{i}.tar.gz' for i in range(1, 4) for v in ('wt', 'R130P')]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as executor:
        list(executor.map(fetch, names))
