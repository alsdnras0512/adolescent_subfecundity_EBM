"""Pick an installed font that supports the Korean figure labels."""
from matplotlib import font_manager


def korean_font():
    installed = {font.name for font in font_manager.fontManager.ttflist}
    for name in ('Malgun Gothic', 'Apple SD Gothic Neo', 'Noto Sans CJK KR',
                 'Noto Sans KR', 'NanumGothic', 'AppleGothic'):
        if name in installed:
            return name
    raise RuntimeError('For Korean figures, install Noto Sans CJK KR, Malgun Gothic, '
                       'Apple SD Gothic Neo, or NanumGothic, and refresh the Matplotlib font cache.')
