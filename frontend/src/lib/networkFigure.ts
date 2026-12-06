import positions from '../data/gene-positions.json';
import type { Entity } from './api';
import type { MapLink } from './graphLayout';

type Point = { x: number; y: number };
type LabelSide = 'start' | 'middle' | 'end';
export type NetworkNode = Point & { gene: Entity; degree: number; labelSide: LabelSide };
const coordinates: Record<string, number[]> = positions;
export const geneLabelSize = 12;
const labelHalfWidth = (symbol: string) => (symbol.length * .82 + (symbol.match(/[MW]/g)?.length ?? 0) * .18) * geneLabelSize / 2 + 2;

export function networkFigure(genes: Entity[], pairs: MapLink[], width: number, spaceLabels = false) {
  const adjacent = new Map(genes.map(gene => [gene.id, new Set<string>()]));
  for (const pair of pairs) {
    adjacent.get(pair.from)!.add(pair.to);
    adjacent.get(pair.to)!.add(pair.from);
  }
  const linked = genes.filter(gene => adjacent.get(gene.id)!.size);
  const isolated = genes.filter(gene => !adjacent.get(gene.id)!.size);
  const points = new Map<string, Point>();
  const clusters = new Map<string, number>();
  const labelSides = new Map<string, LabelSide>();
  const inset = 20;
  const small = genes.length <= 24;
  const spread = spaceLabels && !small;
  const cellWidth = spread ? 3 * Math.max(...genes.map(gene => labelHalfWidth(gene.label))) : 0;
  const cellHeight = 46;
  if (spread) width = Math.max(width, cellWidth * Math.ceil(Math.sqrt(genes.length / 2)) + 2 * inset);
  let height = 0;
  if (linked.length && small) {
    // Keep separate observed components apart even when a pathway has only a few genes.
    const groups: string[][] = [];
    const visited = new Set<string>();
    for (const gene of linked) {
      if (visited.has(gene.id)) continue;
      const group = [gene.id];
      visited.add(gene.id);
      for (const id of group) for (const neighbor of adjacent.get(id)!) {
        if (!visited.has(neighbor)) { visited.add(neighbor); group.push(neighbor); }
      }
      groups.push(group);
    }
    groups.sort((a, b) => b.length - a.length);
    const columns = Math.min(groups.length, Math.max(1, Math.floor(width / 220)));
    const cell = width / columns;
    for (let row = 0; row < groups.length; row += columns) {
      const line = groups.slice(row, row + columns);
      const largest = Math.max(...line.map(group => group.length));
      const rowHeight = largest >= 10 ? Math.ceil(largest / 2) * 27 + 36 : Math.max(114, 75 + largest * 18);
      line.forEach((group, i) => {
        const cx = cell * (i + .5);
        const cy = height + rowHeight / 2;
        group.forEach((id, j) => {
          if (group.length >= 10) {
            // Place labels outside the links, with a distinct vertical slot on each side.
            const half = Math.ceil(group.length / 2);
            const left = j < half;
            const rank = left ? j : j - half;
            const count = left ? half : group.length - half;
            const arc = .6 + .4 * Math.sin(Math.PI * (rank + .5) / count);
            const offset = Math.min(135, cell / 2 - 74) * arc;
            points.set(id, { x: Math.round(cx + (left ? -offset : offset)), y: Math.round(cy + (rank - (count - 1) / 2) * 27) });
            labelSides.set(id, left ? 'end' : 'start');
            return;
          }
          const angle = group.length === 2 ? j * Math.PI : -Math.PI / 2 + j * 2 * Math.PI / group.length;
          points.set(id, { x: Math.round(cx + Math.cos(angle) * Math.min(cell * .32, 100)),
            y: Math.round(cy + Math.sin(angle) * (rowHeight / 2 - 28)) });
        });
      });
      height += rowHeight;
    }
  } else if (linked.length) {
    height = Math.round(Math.min(488, Math.max(300, width * .44)));
    const columns = spread ? Math.floor((width - 2 * inset) / cellWidth) : 0;
    const rows = spread ? Math.ceil(linked.length * 1.25 / columns) : 0;
    if (spread) height = Math.max(height, rows * cellHeight);
    const coords = linked.map(gene => coordinates[gene.ids?.entrez ?? '']);
    const placed = coords.filter(Boolean);
    const xs = placed.map(point => point[0]);
    const ys = placed.map(point => point[1]);
    const minX = placed.length ? Math.min(...xs) : 0, minY = placed.length ? Math.min(...ys) : 0;
    const spanX = Math.max(1, Math.max(...xs) - minX), spanY = Math.max(1, Math.max(...ys) - minY);
    const slots = Array.from({ length: columns * rows }, (_, i) => ({
      x: inset + (i % columns + .5) * cellWidth, y: (Math.floor(i / columns) + .5) * height / rows
    }));
    linked.forEach((gene, i) => {
      const point = coords[i];
      if (point) clusters.set(gene.id, point[2]);
      // Local curation can introduce participants absent from the pinned BioGRID layout.
      const angle = i * 2 * Math.PI / linked.length;
      const x = point ? (point[0] - minX) / spanX : .5 + .48 * Math.cos(angle);
      const y = point ? (point[1] - minY) / spanY : .5 + .48 * Math.sin(angle);
      const pointX = Math.round(inset + x * (width - 2 * inset));
      const pointY = Math.round(18 + y * (height - 42));
      if (spread) {
        // Keep each gene near its network position while reserving a readable label slot.
        let closest = 0, distance = Infinity;
        slots.forEach((slot, index) => {
          const squared = (slot.x - pointX) ** 2 + (slot.y - pointY) ** 2;
          if (squared < distance) { closest = index; distance = squared; }
        });
        points.set(gene.id, slots.splice(closest, 1)[0]);
      } else points.set(gene.id, { x: pointX, y: pointY });
    });
  }

  const split = height;
  if (isolated.length) {
    const columns = Math.min(isolated.length, Math.max(1, Math.floor((width - 2 * inset) / (spread ? cellWidth : small ? 81 : 13))));
    const rowHeight = spread ? cellHeight : small ? 38 : 13;
    const spacing = small || spread ? (width - 2 * inset) / columns : 13;
    const start = spread ? 53 : 41;
    isolated.forEach((gene, i) => points.set(gene.id, {
      x: Math.round(inset + spacing * ((i % columns) + .5)),
      y: height + start + Math.floor(i / columns) * rowHeight
    }));
    height += start + Math.ceil(isolated.length / columns) * rowHeight;
  }

  const nodes: NetworkNode[] = genes.map(gene => ({ gene, degree: adjacent.get(gene.id)!.size, ...points.get(gene.id)!,
    labelSide: labelSides.get(gene.id) ?? 'middle' }));
  const within = genes.length > 180
    ? pairs.filter(pair => clusters.has(pair.from) && clusters.get(pair.from) === clusters.get(pair.to)) : [];
  const path = (links: MapLink[]) => links.map(pair => segment(points.get(pair.from)!, points.get(pair.to)!)).join('');
  return { nodes, points, adjacent, split, width, height, small, isolated: isolated.length, edges: path(pairs), within: path(within) };
}

export function networkLabels(figure: ReturnType<typeof networkFigure>, allLabels: boolean, zoom: number,
  view: { left: number; top: number; width: number; height: number }, focused: string, highlighted: Set<string>) {
  const { left, top, width, height } = view;
  const right = left + width, bottom = top + height;
  const visible = figure.nodes.filter(node => {
    const x = node.x * zoom, y = node.y * zoom;
    return x >= left && x < right && y >= top && y < bottom;
  });
  if (figure.small && zoom === 1) return visible.map(({ gene, x, y, labelSide }) => ({
    gene, x: x + (labelSide === 'start' ? 9 : labelSide === 'end' ? -9 : 0),
    y: y + (labelSide === 'middle' ? 18 : 4), anchor: labelSide
  }));

  const neighbors = new Set<string>();
  for (const id of [focused, ...highlighted]) for (const neighbor of figure.adjacent.get(id) ?? []) neighbors.add(neighbor);
  const priority = (id: string) => id === focused ? 3 : highlighted.has(id) ? 2 : neighbors.has(id) ? 1 : 0;
  if (!allLabels) visible.sort((a, b) => priority(b.gene.id) - priority(a.gene.id) || b.degree - a.degree);

  const occupied: { left: number; right: number; top: number; bottom: number }[] = [];
  const labels: { gene: Entity; x: number; y: number; anchor: LabelSide }[] = [];
  const gap = 22 / zoom;
  for (const node of visible) {
    const half = labelHalfWidth(node.gene.label);
    const x = Math.max(left + half, Math.min(right - half, node.x * zoom));
    const markScale = allLabels ? 1 : zoom;
    const dot = node.y * zoom;
    const above = dot - Math.max(7, (highlighted.has(node.gene.id) ? 8 : 5) * markScale);
    const baseline = above < top + 14 ? dot + 17 : above;
    const y = Math.max(top + 14, Math.min(bottom - 5, baseline));
    const box = { left: x - half, right: x + half, top: y - 14, bottom: y + 5 };
    if (!allLabels && occupied.some(other => box.left < other.right + gap && box.right + gap > other.left
      && box.top < other.bottom + gap && box.bottom + gap > other.top)) continue;
    occupied.push(box);
    labels.push({ gene: node.gene, x: x / zoom, y: y / zoom, anchor: 'middle' });
  }
  return labels;
}

export const segment = (a: Point, b: Point) => 'M' + a.x + ' ' + a.y + 'L' + b.x + ' ' + b.y;
