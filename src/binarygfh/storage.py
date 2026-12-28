"""Local or token-authenticated CNAF I/O, without changing numerical drivers.

Logical paths remain the GPFS paths used in existing configuration JSON.
Remote I/O is explicit, never inferred from an I/O failure.
"""
from contextlib import contextmanager
from contextvars import ContextVar
from fnmatch import fnmatchcase
from pathlib import Path
import hashlib
import os
import re
import subprocess
import tempfile
from urllib.parse import quote

DEFAULT_ROOT="/storage/gpfs_virgo/virgo4/virgo/RomePSS"
DEFAULT_URL="https://xfer-archive.cr.cnaf.infn.it:8443/virgo4/virgo/RomePSS"
_ACTIVE=ContextVar("pbh_storage",default=None)


class GFALStorage:
    def __init__(self,root=DEFAULT_ROOT,url=DEFAULT_URL,*,cache_dir=None,
                 wrapper=None,retries=3,cache_files=2):
        self.root=Path(root)
        self.url=url.rstrip("/")
        self.owned_cache=cache_dir is None
        self.cache=Path(cache_dir or tempfile.mkdtemp(prefix="pbh_gfal_")).absolute()
        self.cache.mkdir(parents=True,exist_ok=True)
        self.wrapper=Path(wrapper or ("gfal_with_token.sh" if Path("gfal_with_token.sh").is_file()
                                     else Path.home()/"gfal_with_token.sh")).absolute()
        self.retries=int(retries)
        self.cache_files=int(cache_files)
        if self.retries<1 or self.cache_files<1:
            raise ValueError("Positive GFAL retry and cache limits required")

    def close(self):
        if self.owned_cache:
            import shutil
            shutil.rmtree(self.cache,ignore_errors=True)

    def handles(self,path):
        try:
            p=Path(path).expanduser()
            p.relative_to(self.root)
            return ".." not in p.parts
        except (ValueError,TypeError):
            return False

    def remote(self,path):
        if not self.handles(path):
            raise ValueError(f"Path outside configured CNAF storage root: {path}")
        return self.url+"/"+quote(Path(path).relative_to(self.root).as_posix(),safe="/")

    def _call(self,command,*args):
        env=os.environ.copy()
        env.pop("LD_LIBRARY_PATH",None); env.pop("LD_PRELOAD",None)
        if "BEARER_TOKEN_FILE" not in env:
            token=Path("maiproxy.jwt") if Path("maiproxy.jwt").is_file() else Path.home()/"maiproxy.jwt"
            env["BEARER_TOKEN_FILE"]=str(token.absolute())
        # No shell=True; no token contents are printed or stored by this code.
        return subprocess.run([str(self.wrapper),command,*map(str,args)],env=env,
                              text=True,capture_output=True)

    @staticmethod
    def _missing(result):
        # An auth/service error must never be mistaken for a missing product.
        msg=(result.stderr+"\n"+result.stdout).lower()
        if result.returncode in (126,127) or any(x in msg for x in ("permission denied","unauthorized","forbidden","command not found","authentication failed")):
            return False
        return bool(re.search(r"no such file or directory|\benoent\b|\bhttp(?:/\S+)?\s+404\b|\bstatus(?: code)?\s*[:=]?\s*404\b",msg))

    @staticmethod
    def _error(operation,result):
        return OSError(f"{operation} failed (exit {result.returncode}): {result.stderr.strip() or result.stdout.strip()}")

    def stat(self,path):
        """MATLAB check_if_file_exists: (exists, nonempty, size_bytes)."""
        r=self._call("gfal-stat",self.remote(path))
        if r.returncode:
            if self._missing(r):
                return False,False,0
            raise self._error("gfal-stat",r)
        m=re.search(r"\bSize:\s*(\d+)",r.stdout,re.I)
        if not m:
            raise OSError(f"Cannot parse gfal-stat size for {path}")
        size=int(m.group(1))
        return True,size>0,size

    def list(self,directory,pattern="*"):
        r=self._call("gfal-ls",self.remote(directory))
        if r.returncode:
            if self._missing(r):
                return []
            raise self._error("gfal-ls",r)
        names=[]
        for line in r.stdout.splitlines():
            name=line.strip().rstrip("/")
            if not name or name in (".",".."):
                continue
            if "/" in name or name in names:
                raise OSError(f"Unexpected/duplicate gfal-ls entry for {directory}: {name!r}")
            names.append(name)
        return sorted(Path(directory)/n for n in names if fnmatchcase(n,pattern))

    def download(self,path,*,expected_size=None):
        path=Path(path)
        # Cache keyed by full path. Never trust a zero-size or partially copied file.
        key=hashlib.sha256(str(path).encode()).hexdigest()[:24]
        dest=self.cache/(key+"_"+path.name)
        if expected_size is None:
            exists,nonempty,size=self.stat(path)
            if not exists: raise FileNotFoundError(path)
            if not nonempty: raise ValueError(f"Empty remote file: {path}")
        else:
            size=int(expected_size)
            if size<=0: raise ValueError(f"Invalid expected size: {path}")
        if dest.is_file() and dest.stat().st_size==size:
            os.utime(dest,None)
            return dest
        tmp=dest.with_suffix(dest.suffix+".part")
        for _ in range(self.retries):
            tmp.unlink(missing_ok=True)
            r=self._call("gfal-copy",self.remote(path),tmp.as_uri())
            if r.returncode==0 and tmp.is_file() and tmp.stat().st_size==size:
                tmp.replace(dest)
                # Bounded SFDB cache; MAT products use the same cache.
                files=sorted((p for p in self.cache.iterdir() if p.is_file() and not p.name.endswith(".part")),
                             key=lambda p:p.stat().st_mtime)
                for p in files[:-self.cache_files]:
                    if p!=dest: p.unlink()
                return dest
        tmp.unlink(missing_ok=True)
        raise self._error(f"gfal-copy/download or size validation for {path}",r)

    def upload(self,local,path):
        """MATLAB copy_file, but preserve Python's no-overwrite policy."""
        local=Path(local).absolute()
        if not local.is_file() or local.stat().st_size==0:
            raise ValueError(f"Missing/empty upload source: {local}")
        if self.stat(path)[0]:
            raise FileExistsError(path)
        for _ in range(self.retries):
            # -p makes destination parent directories; deliberately omit -f.
            r=self._call("gfal-copy","-p",local.as_uri(),self.remote(path))
            if r.returncode==0:
                exists,nonempty,size=self.stat(path)
                if exists and nonempty and size==local.stat().st_size:
                    return
                raise OSError(f"Remote upload size mismatch: {path}")
            if self.stat(path)[0]:
                raise OSError(f"Failed transfer left a destination at {path}; inspect before retrying")
        raise self._error("gfal-copy/upload",r)


@contextmanager
def use_storage(storage):
    token=_ACTIVE.set(storage)
    try:
        yield storage
    finally:
        _ACTIVE.reset(token)
        if storage is not None: storage.close()


def backend(path):
    s=_ACTIVE.get()
    return s if s is not None and s.handles(path) else None


def check_if_file_exists(path):
    s=backend(path)
    if s: return s.stat(path)
    p=Path(path)
    if not p.exists(): return False,False,0
    size=p.stat().st_size
    return True,size>0,size


def file_exists(path):
    return check_if_file_exists(path)[0]


def list_files(directory,pattern="*"):
    s=backend(directory)
    return s.list(directory,pattern) if s else sorted(Path(directory).glob(pattern))


def materialize(path,*,expected_size=None):
    s=backend(path)
    return s.download(path,expected_size=expected_size) if s else Path(path)


def copy_file(local,path):
    s=backend(path)
    if s: return s.upload(local,path)
    p=Path(path)
    if p.exists(): raise FileExistsError(p)
    p.parent.mkdir(parents=True,exist_ok=True)
    import shutil
    with p.open("xb") as f,Path(local).open("rb") as src:
        shutil.copyfileobj(src,f)


def loadmat(path,*args,**kwargs):
    from scipy.io import loadmat as read
    # scipy also accepts open file objects.
    return read(materialize(path) if isinstance(path,(str,os.PathLike)) else path,*args,**kwargs)


def make_storage(settings):
    if settings.get("storage","filesystem")!="gfal":
        return None
    return GFALStorage(settings.get("storage_root",DEFAULT_ROOT),settings.get("storage_url",DEFAULT_URL),
                       cache_dir=settings.get("storage_cache"),wrapper=settings.get("gfal_wrapper"),
                       cache_files=settings.get("cache_files",2))
