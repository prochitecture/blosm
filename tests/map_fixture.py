"""Import the checkout as a package without executing the Blender addon."""
from pathlib import Path
from types import ModuleType
import sys

ROOT = Path(__file__).resolve().parents[1]
package = sys.modules['fixture'] = ModuleType('fixture')
package.__path__ = [str(ROOT)]


class Session:
    closed = False
    def ticket(self, key): return key
    def accepts(self, ticket): return not self.closed
    def invalidate(self): pass


class Transport:
    def __init__(self, **options):
        self.requests = {}
        self.options = options
        self.results = []
        self.closed = False

    def submit(self, request):
        i = len(self.requests)
        self.requests[i] = request
        return i

    def poll(self):
        return self.results.pop() if self.results else None

    def close(self):
        self.closed = True
