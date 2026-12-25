"""Exercise the controls without Blender or a live provider."""
from pathlib import Path
from types import ModuleType
import sys
import unittest

package = sys.modules['mock_viewport'] = ModuleType('mock_viewport')
package.__path__ = [str(Path(__file__).resolve().parents[1]/'viewport')]
from mock_viewport.fields import Choices, TextField
from mock_viewport.ui import InputEvent, Router, Rect, Container, HANDLED


class Controls(unittest.TestCase):
    def setUp(self):
        self.chosen = []
        self.popup = Choices('results', self.chosen.append)
        self.popup.reset(['A','B','C'], [1])
        self.popup.layout(Rect(10,10,140,60))
        self.clip = '東京'
        self.changed = []
        self.field = TextField('input','Find', self.changed.append,
                               lambda:self.chosen.append(self.popup.selected),
                               self.popup.navigate,self.clipboard)
        self.field.rect = Rect(10,75,140,30)
        root = Container('mock', [self.field,self.popup])
        root.rect = Rect(10,10,140,100)
        self.router = Router(root)
        self.send('LEFTMOUSE', x=50, y=80)
        self.send('LEFTMOUSE','RELEASE', x=50, y=80)

    def clipboard(self, value=None):
        if value is not None:
            self.clip = value
        return self.clip

    def send(self, key, value='PRESS', **kwargs):
        self.assertEqual(self.router.handle(InputEvent(key,value,**kwargs)), HANDLED)

    def test_edit(self):
        self.send('V', ctrl=True)
        self.send('A', text='а')
        self.send('LEFT_ARROW', shift=True)
        self.send('X', ctrl=True)
        self.assertEqual((self.field.value,self.clip), ('東京','а'))
        self.send('HOME')
        self.send('DEL')
        self.assertEqual(self.field.value, '京')
        self.send('A',ctrl=True)
        self.send('N',text='N')
        self.assertEqual(self.field.value,'N')
        self.send('DOWN_ARROW')
        self.send('DOWN_ARROW')
        self.send('RET')
        self.assertEqual(self.chosen,[2])
        self.assertEqual(self.popup.first,1)

    def test_capture(self):
        self.send('LEFTMOUSE',x=20,y=60)
        self.send('MOUSEMOVE',x=200,y=10)
        self.send('LEFTMOUSE','RELEASE',x=20,y=60)
        self.assertEqual(self.chosen,[])
        self.send('LEFTMOUSE',x=20,y=60)
        self.send('LEFTMOUSE','RELEASE',x=20,y=60)
        self.assertEqual(self.chosen,[0])
        self.popup.visible = False
        self.assertIsNone(self.router.root.hit(20,60))


if __name__ == '__main__':
    unittest.main()
