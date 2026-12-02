import csv
import math
import os
import random
import re
import subprocess
import xml.sax.saxutils as xml
from pathlib import Path

root = Path(__file__).resolve().parent
out = root / 'results'
out.mkdir(exist_ok=True)
executables = {'pi': root / 'task_1_pi/pi', 'hull': root / 'task_2_hull/hull', 'plate': root / 'task_3_dirichlet/dirichlet', 'option': root / 'task_4_option/option'}
random.seed(2026)


def run(args, data=None):
    p = subprocess.run([str(executables[args[0]]), *map(str, args[1:])], input=data, text=True, capture_output=True, check=True, env={**os.environ, 'OMP_DYNAMIC': 'FALSE'})
    text = p.stdout + p.stderr
    return float(re.search(r'seconds\s+([0-9.eE+-]+)', text).group(1)), text


def svg_plot(path, title, xlabel, ylabel, series):
    width, height = 780, 480
    left, top, right, bottom = 85, 55, 30, 65
    values = [v for points in series.values() for _, v in points]
    ymin, ymax = 0, max(values) * 1.12 if values else 1
    xs = sorted({x for points in series.values() for x, _ in points})
    xmin, xmax = min(xs), max(xs)
    if xmin == xmax:
        xmax += 1
    def px(x): return left + (x - xmin) / (xmax - xmin) * (width - left - right)
    def py(y): return height - bottom - (y - ymin) / (ymax - ymin) * (height - top - bottom)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">', '<rect width="100%" height="100%" fill="white"/>', f'<text x="{width/2}" y="30" text-anchor="middle" font-size="20">{xml.escape(title)}</text>']
    for i in range(6):
        y = ymax * i / 5
        parts += [f'<line x1="{left}" y1="{py(y):.1f}" x2="{width-right}" y2="{py(y):.1f}" stroke="#ddd"/>', f'<text x="{left-12}" y="{py(y)+5:.1f}" text-anchor="end" font-size="12">{y:.3g}</text>']
    for x in xs:
        parts.append(f'<text x="{px(x):.1f}" y="{height-bottom+24}" text-anchor="middle" font-size="12">{x:g}</text>')
    colors = ['#2456a6', '#d14a30', '#238765', '#9252a3', '#d19a23', '#555']
    for i, (name, points) in enumerate(series.items()):
        color = colors[i % len(colors)]
        coords = ' '.join(f'{px(x):.1f},{py(y):.1f}' for x, y in points)
        parts.append(f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="2.5"/>')
        for x, y in points:
            parts.append(f'<circle cx="{px(x):.1f}" cy="{py(y):.1f}" r="4" fill="{color}"/>')
        parts += [f'<line x1="{left+125*i}" y1="{height-18}" x2="{left+125*i+24}" y2="{height-18}" stroke="{color}" stroke-width="3"/>', f'<text x="{left+125*i+30}" y="{height-14}" font-size="12">{xml.escape(name)}</text>']
    parts += [f'<text x="{width/2}" y="{height-bottom+47}" text-anchor="middle" font-size="13">{xml.escape(xlabel)}</text>', f'<text transform="translate(20 {height/2}) rotate(-90)" text-anchor="middle" font-size="13">{xml.escape(ylabel)}</text>', '</svg>']
    path.write_text('\n'.join(parts))


def hull_svg(path, points, hull):
    width = height = 600
    def coord(p): return f'{30+p[0]*540:.1f},{570-p[1]*540:.1f}'
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="600" height="600" viewBox="0 0 600 600">', '<rect width="600" height="600" fill="white"/>']
    parts += [f'<circle cx="{30+x*540:.1f}" cy="{570-y*540:.1f}" r="2" fill="#718096"/>' for x,y in points]
    parts.append(f'<polygon points="{" ".join(map(coord,hull))}" fill="#3589b322" stroke="#1c5a95" stroke-width="3"/>')
    parts.append('</svg>')
    path.write_text('\n'.join(parts))

rows = []
config = [('pi', '1000000', ['pi', 1000000]), ('pi', '10000000', ['pi', 10000000]), ('hull', '20000', ['hull']), ('hull', '100000', ['hull']), ('plate', '64', ['plate', 64, 16, 1e-4, 5000]), ('plate', '128', ['plate', 128, 32, 1e-4, 5000]), ('option_mcg', '100000', ['option', 100000, None, 100, 100, .05, .2, 1, 'mcg']), ('option_mcg', '1000000', ['option', 1000000, None, 100, 100, .05, .2, 1, 'mcg']), ('option_sobol', '100000', ['option', 100000, None, 100, 100, .05, .2, 1, 'sobol']), ('option_sobol', '1000000', ['option', 1000000, None, 100, 100, .05, .2, 1, 'sobol'])]
inputs = {}
for n in (20000, 100000):
    pts = [(random.random(), random.random()) for _ in range(n)]
    inputs[str(n)] = str(n) + '\n' + ''.join(f'{x:.12f} {y:.12f}\n' for x, y in pts)
    if n == 20000:
        _, result = run(['hull', 1], inputs[str(n)])
        lines = result.splitlines()
        count = int(lines[0])
        boundary = [tuple(map(float, line.split())) for line in lines[1:count+1]]
        hull_svg(out / 'hull.svg', pts[:2000], boundary)
for task, size, base in config:
    for nt in (1, 2, 4, 8):
        args = base.copy()
        if task.startswith('option'):
            args[2] = nt
        else:
            args.append(nt)
        trials = [run(args, inputs.get(size) if task == 'hull' else None)[0] for _ in range(3)]
        elapsed = sorted(trials)[1]
        rows.append((task, size, nt, elapsed))
        print(task, size, nt, elapsed, flush=True)
with (out / 'timings.csv').open('w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['task', 'size', 'threads', 'seconds', 'speedup', 'efficiency'])
    for task, size, nt, elapsed in rows:
        t1 = next(t for a,b,c,t in rows if a == task and b == size and c == 1)
        w.writerow([task, size, nt, elapsed, t1 / elapsed, t1 / elapsed / nt])
for task in sorted(set(row[0] for row in rows)):
    for metric, title, label in [('time', 'Время выполнения', 'Секунды'), ('speedup', 'Ускорение', 'T1/Tp'), ('efficiency', 'Эффективность', 'T1/(p·Tp)')]:
        data = {}
        for a,b,c,t in rows:
            if a != task: continue
            t1 = next(v for x,y,z,v in rows if x == a and y == b and z == 1)
            value = {'time': t, 'speedup': t1/t, 'efficiency': t1/t/c}[metric]
            data.setdefault(b, []).append((c,value))
        svg_plot(out / f'{task}_{metric}.svg', f'{task}: {title}', 'Потоки', label, data)
accuracy = []
for gen in ('mcg', 'sobol'):
    for n in (1000, 10000, 100000, 1000000):
        _, result = run(['option', n, 4, 100, 100, .05, .2, 1, gen])
        accuracy.append((gen, n, float(re.search(r'error\s+([0-9.eE+-]+)', result).group(1))))
with (out / 'accuracy.csv').open('w', newline='') as f:
    w = csv.writer(f); w.writerow(['generator', 'samples', 'absolute_error']); w.writerows(accuracy)
svg_plot(out / 'option_accuracy.svg', 'Погрешность цены опциона', 'Количество испытаний', 'Абсолютная ошибка', {g: [(n,e) for a,n,e in accuracy if a==g] for g in ('mcg','sobol')})

folders = {'pi': root / 'task_1_pi', 'hull': root / 'task_2_hull', 'plate': root / 'task_3_dirichlet', 'option': root / 'task_4_option'}
for folder in folders.values():
    (folder / 'results').mkdir(exist_ok=True)
for file in out.iterdir():
    if file.name == 'timings.csv':
        data = list(csv.DictReader(file.open()))
        for task, folder in folders.items():
            selected = [row for row in data if row['task'] == task or task == 'option' and row['task'].startswith('option_')]
            with (folder / 'results/timings.csv').open('w', newline='') as target:
                writer = csv.DictWriter(target, fieldnames=data[0].keys())
                writer.writeheader(); writer.writerows(selected)
        file.unlink()
    else:
        name = file.name
        task = 'option' if name.startswith('option_') or name == 'accuracy.csv' else 'plate' if name.startswith('plate_') else 'hull' if name.startswith('hull') else 'pi'
        file.replace(folders[task] / 'results' / name)
out.rmdir()
