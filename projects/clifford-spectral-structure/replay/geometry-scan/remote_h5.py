"""Random access to public HDF5, with a bounded number of read retries."""
import io
import re
import time
import urllib.request


class RemoteFile(io.RawIOBase):
    chunk = 131072

    def __init__(self, url):
        self.url = url
        self.pos = 0
        self.cache = {}
        block, info = self.fetch(0, self.chunk-1)
        self.cache[0] = block
        self.size = int(info['Content-Range'].split('/')[-1])
        self.etag = info['ETag']
        self.version = info.get('x-amz-version-id')

    def fetch(self, first, last):
        headers = {'Range': f'bytes={first}-{last}'}
        if hasattr(self,'etag'):
            headers['If-Match'] = self.etag
        for attempt in range(3):
            try:
                req = urllib.request.Request(self.url, headers=headers)
                with urllib.request.urlopen(req, timeout=25) as resp:
                    cr = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',resp.headers.get('Content-Range',''))
                    if resp.status != 206 or cr is None or int(cr[1]) != first:
                        raise OSError('Unexpected range response')
                    payload = resp.read()
                    if len(payload)!=int(cr[2])-first+1:
                        raise OSError('Short read')
                    return payload,resp.headers
            except OSError:
                if attempt==2:
                    raise
                time.sleep(attempt+1)

    def seek(self, offset, whence=0):
        self.pos = (0,self.pos,self.size)[whence]+offset
        return self.pos

    def tell(self):
        return self.pos

    def readinto(self, target):
        limit = min(len(target),max(0,self.size-self.pos))
        done = 0
        while done<limit:
            idx,offset = divmod(self.pos,self.chunk)
            if idx not in self.cache:
                start = idx*self.chunk
                self.cache[idx] = self.fetch(start,min(self.size-1,start+self.chunk-1))[0]
            block = self.cache[idx]
            length = min(limit-done,len(block)-offset)
            if length<=0:
                raise OSError('Invalid HDF5 range')
            target[done:done+length] = block[offset:offset+length]
            self.pos += length
            done += length
        return done
