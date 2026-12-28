"""Read a frame's widget styles without keeping live Blender RNA references."""
from dataclasses import dataclass


def _mix(a, b, amount):
    return tuple(x + (y-x)*amount for x, y in zip(a, b))


@dataclass(frozen=True)
class Style:
    background: tuple
    outline: tuple
    text: tuple
    roundness: float
    item: tuple
    shading: tuple

    def radius(self, rect):
        return min(rect.width, rect.height) * .5 * self.roundness


def _style(colors, state='NORMAL', *, primary=False):
    selected = state == 'PRESSED' or (primary and state!='DISABLED')
    background = tuple(colors.inner_sel if selected else colors.inner)
    # Blender 4.5 has a single outline for both states.
    outline = tuple(getattr(colors, 'outline_sel', colors.outline) if selected else colors.outline)
    text = tuple(colors.text_sel if selected else colors.text) + (1.,)
    item = tuple(colors.item)
    if state == 'HOVER':
        # Move toward the text color so light themes darken and dark themes lighten.
        background = _mix(background, text, .13)
        item = _mix(item, text, .10)
    elif state == 'DISABLED':
        text = _mix(text, background, .60)
    elif primary and state == 'PRESSED':
        background = _mix(background, (0.,0.,0.,background[3]), .16)
    shading = (colors.shadedown/255., colors.shadetop/255.) if colors.show_shaded else (0., 0.)
    return Style(background, outline, text, colors.roundness, item, shading)


class Theme:
    """Resolve the active preset on redraw, including edits made during a session."""
    def __init__(self, preferences):
        ui = preferences.themes[0].user_interface
        self.font_size = preferences.ui_styles[0].widget.points + 1
        self.button = {state: _style(ui.wcol_tool, state) for state in
                       ('NORMAL', 'HOVER', 'PRESSED', 'DISABLED')}
        self.primary = {state: _style(ui.wcol_tool, state, primary=True) for state in self.button}
        self.slider = {state: _style(ui.wcol_numslider, state) for state in self.button}
        self.tooltip = _style(ui.wcol_tooltip)
        # The native box normally sits over an opaque editor. Give a floating
        # panel a stable backing over both bright skies and dark geometry.
        box = _style(ui.wcol_box)
        backing = _mix(tuple(ui.wcol_menu_back.inner), tuple(ui.wcol_regular.inner), .4)
        self.panel = Style((*backing[:3], .93), tuple(ui.wcol_menu_back.outline),
                           box.text, box.roundness, box.item, box.shading)
