"""Atomic file storage for map choices and news."""
import os
from pathlib import Path
import re
import tempfile


def writable(path,*names):
    """Atomic replacement needs a writable directory and replaceable files."""
    if path is None:
        return False
    try:
        path.mkdir(exist_ok=True)
        for name in names:
            target = path/name
            if target.exists() and (not target.is_file() or not os.access(target,os.W_OK)):
                return False
        with tempfile.TemporaryFile(dir=path):
            return True
    except OSError:
        return False


def atomic(path, content):
    path.parent.mkdir(parents=True,exist_ok=True)
    f = tempfile.NamedTemporaryFile(dir=path.parent,delete=False)
    temp = Path(f.name)
    try:
        with f:
            f.write(content)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def _read_value(root,name,pattern):
    if root:
        try:
            with (root/name).open('rb') as f:
                raw = f.read(64)
            if re.fullmatch(pattern,raw):
                return raw.decode('ascii')
        except OSError:
            pass


class Choice:
    """Resolve the directory at picker startup, keeping failed saves session-local."""
    _unsaved = {}

    def __init__(self,name,default,preferred,config,*,pattern=b'[a-z][a-z0-9_]{0,62}'):
        self.name,self.config = name,config
        self.key = preferred,name
        self.root = preferred if writable(preferred,name) else None
        self.value = self._unsaved.get(self.key) or _read_value(self.root,name,pattern)
        if self.value:
            return
        fallback = _read_value(config(create=False),name,pattern)
        self.value = fallback or default
        if fallback and self.root:
            self._write(fallback)

    def save(self,value):
        if self.value!=value:
            self.value = value
            self._write(value)

    def _write(self,value):
        content = value.encode('ascii')
        try:
            if self.root:
                try:
                    atomic(self.root/self.name,content)
                except OSError:
                    self.root = None
            if not self.root:
                atomic(self.config()/self.name,content)
        except (OSError,RuntimeError,ValueError):
            self._unsaved[self.key] = value
        else:
            self._unsaved.pop(self.key,None)
