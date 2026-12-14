#!/usr/bin/env python3
"""matplotlib 图注碰撞自检 —— 横向轨道图版（坑 133）。

背景：vision 对"结构比对"这类多轨道图会给出冗长且自相矛盾的描述，不可作为排版依据。
      正确做法是程序化量文字包围盒。

用法：
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from fig_text_overlap_qa import collect_texts, check_overlap, C

    texts = []
    ax.text(x, y, s, **kw); texts.append(ax.text(...))   # 或用 collect_texts(ax)
    ...
    fig.canvas.draw()
    problems = check_overlap(fig, texts, ax=ax, thresh=0.02)
    if not problems:
        plt.savefig(out, dpi=170, bbox_inches='tight')

两个必须知道的假警报（踩过）：
  1. 放在负 data-x 的轨道标签（ax.text(-180, y, '实测 ...')）在 axes 外、但在
     bbox_inches='tight' 存出的图里。用"是否越出 axes"判会全报错。
     -> 只用 check_overlap 查"文字之间"，边界另用 check_canvas 且必须传保存后的 fig.bbox。
  2. ax.transData 必须在 set_xlim/set_ylim **之后**使用，否则像素换算全错（同坑 67）。
"""
K = 28  # noqa: F841  (占位, 防止被当成纯工具模块时误用)


def collect_texts(ax):
    """取 axes 上所有 Text 对象（含 annotate 的文本）。"""
    return [t for t in ax.texts]


def _bbox(t, renderer):
    return t.get_window_extent(renderer=renderer)


def _overlap_ratio(a, b):
    x0, x1 = max(a.x0, b.x0), min(a.x1, b.x1)
    y0, y1 = max(a.y0, b.y0), min(a.y1, b.y1)
    if x1 <= x0 or y1 <= y0:
        return 0.0
    inter = (x1 - x0) * (y1 - y0)
    return inter / max(1.0, min(a.width * a.height, b.width * b.height))


def check_overlap(fig, texts=None, ax=None, thresh=0.02, verbose=True):
    """返回 [(ratio, text1, text2), ...]，ratio 为交叠面积占较小者比例。"""
    if texts is None:
        if ax is None:
            raise ValueError('需要 texts 或 ax 之一')
        texts = collect_texts(ax)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    boxes = [(t, _bbox(t, rend)) for t in texts if t.get_text().strip()]
    bad = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            t1, b1 = boxes[i]
            t2, b2 = boxes[j]
            r = _overlap_ratio(b1, b2)
            if r > thresh:
                bad.append((r, t1.get_text().replace('\n', '/'), t2.get_text().replace('\n', '/')))
    if verbose:
        print(f'文字对象 {len(boxes)} 个，碰撞对(>{thresh:.0%}) {len(bad)} 个')
        for r, s1, s2 in sorted(bad, reverse=True)[:20]:
            print(f'  {r * 100:5.1f}%  [{s1}]  x  [{s2}]')
    return bad


def check_canvas(fig, texts, verbose=True):
    """检查是否真的被裁掉。**必须在 savefig(bbox_inches='tight') 之后**、
    用保存后重新读入的 fig.bbox 判断，否则负坐标标签会全部误报。"""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    fb = fig.bbox
    out = []
    for t in texts:
        if not t.get_text().strip():
            continue
        b = _bbox(t, rend)
        if b.x0 < fb.x0 or b.y0 < fb.y0 or b.x1 > fb.x1 or b.y1 > fb.y1:
            out.append(t.get_text().replace('\n', '/')[:40])
    if verbose:
        print('越出画布的文字:', out if out else '无')
    return out
