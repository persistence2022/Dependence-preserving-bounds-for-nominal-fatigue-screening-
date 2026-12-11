"""Tighten excessive axis-title gaps using the ink bounds of the actual font.

Only complete axis-title objects move. Axes, ticks, curves, markers, legends,
data labels, and the canvas retain their original geometry. All measurements
are in the drawing's point coordinates. A 4.5-point gap becomes about 4.1
points at the publication width of 163 mm for a 510.24-point canvas.
"""
import math
import struct
from functools import lru_cache
from reportlab.graphics.shapes import Group, String
from reportlab.pdfbase import pdfmetrics
from legend_layout import IDENTITY, multiply, point, labels, text

TARGET_GAP = 4.5
MIN_GAP = 3.3
MIN_MOVE = 0.6


@lru_cache(maxsize=8192)
def glyph_box(font_name, char):
    """Read the glyph header from the registered TrueType font itself."""
    face = pdfmetrics.getFont(font_name).face
    glyph = face.charToGlyph.get(ord(char), 0)
    lo, hi = face.glyphPos[glyph:glyph + 2]
    if lo == hi:
        return None
    _, x0, y0, x1, y1 = struct.unpack_from('>hhhhh', face.get_table('glyf'), lo)
    scale = 1.0 / face.unitsPerEm
    return tuple(v * scale for v in (x0, y0, x1, y1))


def union(boxes):
    boxes = [b for b in boxes if b is not None]
    return (min(b[0] for b in boxes), min(b[1] for b in boxes),
            max(b[2] for b in boxes), max(b[3] for b in boxes)) if boxes else None


def transformed(box, matrix):
    if box is None:
        return None
    pts = [point(matrix, x, y) for x in (box[0], box[2]) for y in (box[1], box[3])]
    return (min(p[0] for p in pts), min(p[1] for p in pts),
            max(p[0] for p in pts), max(p[1] for p in pts))


def ink_bounds(obj, matrix=IDENTITY):
    if isinstance(obj, String):
        width = pdfmetrics.stringWidth(obj.text, obj.fontName, obj.fontSize)
        cursor = obj.x - (width if obj.textAnchor == 'end' else width / 2 if obj.textAnchor == 'middle' else 0)
        boxes = []
        for char in obj.text:
            box = glyph_box(obj.fontName, char)
            if box:
                boxes.append((cursor + box[0] * obj.fontSize, obj.y + box[1] * obj.fontSize,
                              cursor + box[2] * obj.fontSize, obj.y + box[3] * obj.fontSize))
            cursor += pdfmetrics.stringWidth(char, obj.fontName, obj.fontSize)
        return transformed(union(boxes), matrix)
    if isinstance(obj, Group):
        return union(ink_bounds(child, multiply(matrix, obj.transform)) for child in obj.contents)
    return None


def leaves(obj, matrix=IDENTITY):
    if isinstance(obj, Group):
        for child in obj.contents:
            yield from leaves(child, multiply(matrix, obj.transform))
    else:
        yield obj, matrix


def translate_object(parent, obj, dx, dy):
    # Parent row transforms are pure translations in this publication layout.
    i = parent.contents.index(obj)
    wrapper = Group(obj)
    wrapper.translate(dx, dy)
    parent.contents[i] = wrapper


def apply(drawing, figure):
    if figure == '1':
        return []
    container = drawing.contents[0]
    assert isinstance(container, Group)
    before = list(leaves(drawing))
    geometry_before = [(id(o), tuple(m), repr(o.getProperties())) for o, m in before if not isinstance(o, String)]
    text_before = [(id(o), o.text, o.fontName, o.fontSize) for o, m in before if isinstance(o, String)]
    records = []
    moved_text_ids = set()
    for row in container.contents:
        assert isinstance(row, Group)
        matrix = multiply(container.transform, row.transform)
        assert matrix[:4] == (1, 0, 0, 1), matrix
        panels = dict(labels(row, container.transform))
        for panel, (px, py) in panels.items():
            # The two exceptional full-width panels retain their own axis frame.
            x, bottom, width, height = px + 35, py - 106, 193, 98
            if figure == '6' and panel == 'e':
                x, bottom, width, height = 115, py - 121, 365, 111
            if figure == '9' and panel == 'c':
                # Decision matrix has one full-width load axis at its bottom.
                x, bottom, width, height = 97, py - 64, 394, 51
            top = bottom + height
            objects = list(row.contents)
            boxes = {id(o): ink_bounds(o, matrix) for o in objects}
            vertical = [o for o in objects if isinstance(o, Group)
                        and o.transform[:4] == (0, 1, -1, 0)
                        and boxes[id(o)] and x - 60 < boxes[id(o)][2] < x
                        and abs((boxes[id(o)][1] + boxes[id(o)][3]) / 2 - (bottom + height / 2)) < 15]
            # Axis titles have an approximately centred anchor in the original
            # layout and occupy the band below the existing tick strings.
            horizontal = [o for o in objects if boxes[id(o)] and text(o)
                          and bottom - 38 < (boxes[id(o)][1] + boxes[id(o)][3]) / 2 < bottom - 18
                          and abs((boxes[id(o)][0] + boxes[id(o)][2]) / 2 - (x + width / 2)) < 5
                          and o not in vertical]
            assert len(vertical) <= 1 and len(horizontal) <= 1, (figure, panel, [text(o) for o in vertical], [text(o) for o in horizontal])
            for orientation, candidates in [('y', vertical), ('x', horizontal)]:
                if not candidates:
                    continue
                title = candidates[0]
                box = boxes[id(title)]
                tick_boxes = []
                for o in objects:
                    b = boxes[id(o)]
                    if o is title or o in vertical or not b or not text(o):
                        continue
                    if orientation == 'y':
                        if x - 45 <= b[0] and b[2] < x - 1 and bottom - 5 <= (b[1]+b[3])/2 <= top + 5:
                            tick_boxes.append(b)
                    else:
                        if x - 25 <= (b[0]+b[2])/2 <= x + width + 25 and bottom - 23 < b[1] and b[3] < bottom + 1:
                            tick_boxes.append(b)
                if not tick_boxes:
                    continue
                ticks = union(tick_boxes)
                gap = ticks[0] - box[2] if orientation == 'y' else ticks[1] - box[3]
                movement = gap - MIN_GAP if gap < MIN_GAP else max(0.0, gap - TARGET_GAP)
                if abs(movement) < MIN_MOVE:
                    movement = 0.0
                dx, dy = (movement, 0.0) if orientation == 'y' else (0.0, movement)
                if movement:
                    for child, _ in leaves(title):
                        assert isinstance(child, String), ('nontext axis title', figure, panel)
                        moved_text_ids.add(id(child))
                    translate_object(row, title, dx, dy)
                records.append({'action':'axis_title_spacing','figure':figure,'panel':panel,
                                'axis':orientation,'text':text(title),'title_ink_before':list(box),
                                'tick_ink_bounds':list(ticks),'gap_before_pt':gap,
                                'gap_after_pt':gap-movement,'dx':dx,'dy':dy,
                                'target_gap_pt':TARGET_GAP,'font_bounds':'actual TrueType glyph headers'})
    after = list(leaves(drawing))
    assert geometry_before == [(id(o), tuple(m), repr(o.getProperties())) for o, m in after if not isinstance(o, String)], 'Nontext geometry changed'
    assert text_before == [(id(o), o.text, o.fontName, o.fontSize) for o, m in after if isinstance(o, String)], 'Text content or font changed'
    before_positions = {id(o):tuple(m) for o,m in before if isinstance(o,String)}
    assert all(tuple(m)==before_positions[id(o)] for o,m in after if isinstance(o,String) and id(o) not in moved_text_ids), 'Non-axis text moved'
    for o,m in after:
        if isinstance(o,String) and id(o) in moved_text_ids:
            b=ink_bounds(o,m)
            assert b is None or (b[0]>=0 and b[1]>=0 and b[2]<=drawing.width and b[3]<=drawing.height), ('Clipped axis title',figure,o.text,b)
    records.append({'action':'axis_spacing_invariants','figure':figure,
                    'nontext_geometry_unchanged':True,'text_and_fonts_unchanged':True,
                    'non_axis_text_positions_unchanged':True,'moved_titles':sum(bool(r.get('dx') or r.get('dy'))for r in records)})
    return records
