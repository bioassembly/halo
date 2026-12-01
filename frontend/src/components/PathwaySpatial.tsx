import { useEffect, useRef } from 'react';
import type dataset from '../data/pathways.json';

export type Pathway = (typeof dataset.pathways)[number];
export type Selection = { step?: string; molecule?: string };
type Point = { x: number; y: number; z: number };
type Camera = { yaw: number; pitch: number };
const initial = { yaw: 0.22, pitch: -0.18 };

function rotate(x: number, y: number, z: number, { yaw, pitch }: Camera): Point {
  const yawX = x * Math.cos(yaw) + z * Math.sin(yaw);
  const yawZ = -x * Math.sin(yaw) + z * Math.cos(yaw);
  return { x: yawX, y: y * Math.cos(pitch) - yawZ * Math.sin(pitch), z: y * Math.sin(pitch) + yawZ * Math.cos(pitch) };
}

function border(from: Point, to: Point, width: number, height: number) {
  const dx = to.x - from.x;
  const dy = to.y - from.y;
  const ratio = Math.min((width / 2 + 2) / Math.abs(dx), (height / 2 + 2) / Math.abs(dy), .42);
  return { x: from.x + dx * ratio, y: from.y + dy * ratio };
}

function paint(canvas: HTMLCanvasElement, pathway: Pathway, camera: Camera, selection: Selection) {
  const context = canvas.getContext('2d');
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  if (!context || !width || !height) return undefined;
  const pixelRatio = Math.min(window.devicePixelRatio || 1, 2);
  if (canvas.width !== Math.round(width * pixelRatio) || canvas.height !== Math.round(height * pixelRatio)) {
    canvas.width = Math.round(width * pixelRatio);
    canvas.height = Math.round(height * pixelRatio);
  }
  context.setTransform(pixelRatio, 0, 0, pixelRatio, 0, 0);
  context.clearRect(0, 0, width, height);
  const portrait = width < 610;
  const w = portrait ? 80 : 119;
  const h = portrait ? 40 : 49;
  const middleColumn = Math.max(...pathway.nodes.map(node => node.column)) / 2;
  const middleRow = Math.max(...pathway.nodes.map(node => node.row)) / 2;
  const world = pathway.nodes.map(node => {
    const column = node.column - middleColumn;
    const row = node.row - middleRow;
    const point = rotate(portrait ? row * 160 : column * 225, portrait ? column * 158 : row * 143,
      row * 65 + (node.column % 2 ? 67 : -16), camera);
    const perspective = 1400 / Math.max(700, 1400 - point.z);
    return { node, point: { ...point, x: point.x * perspective, y: point.y * perspective } };
  });
  const xs = world.map(({ point }) => point.x);
  const ys = world.map(({ point }) => point.y);
  const scale = Math.min(1.2, Math.max(1, width - w - 24) / Math.max(1, Math.max(...xs) - Math.min(...xs)),
    Math.max(1, height - h - 28) / Math.max(1, Math.max(...ys) - Math.min(...ys)));
  const centerX = (Math.max(...xs) + Math.min(...xs)) / 2;
  const centerY = (Math.max(...ys) + Math.min(...ys)) / 2;
  const points = new Map(world.map(({ node, point }) => [node.id, {
    ...point, x: width / 2 + (point.x - centerX) * scale, y: height / 2 + (point.y - centerY) * scale
  }]));
  const lines = pathway.edges.map(edge => {
    const start = points.get(edge.from)!;
    const end = points.get(edge.to)!;
    return { edge, a: border(start, end, w, h), b: border(end, start, w, h) };
  });
  const activeEdge = pathway.edges.find(edge => edge.id === selection.step);
  const nodes = pathway.nodes.map(node => ({ node, point: points.get(node.id)! })).sort((a, b) => a.point.z - b.point.z);
  context.textAlign = 'center';
  context.textBaseline = 'middle';
  for (const { edge, a, b } of lines) {
    const component = edge.kind === 'component';
    const active = edge.id === selection.step;
    const color = active ? '#143f68' : component ? '#5b7185' : '#315f85';
    const angle = Math.atan2(b.y - a.y, b.x - a.x);
    context.strokeStyle = color;
    context.lineWidth = active ? 3 : 1.6;
    context.setLineDash(component ? [5, 4] : []);
    context.beginPath();
    context.moveTo(a.x, a.y);
    context.lineTo(b.x, b.y);
    context.stroke();
    context.setLineDash([]);
    context.beginPath();
    context.moveTo(b.x, b.y);
    for (const offset of [-.5, .5]) context.lineTo(b.x - 8 * Math.cos(angle + offset), b.y - 8 * Math.sin(angle + offset));
    context.closePath();
    context.fillStyle = component ? '#fbfcfd' : color;
    context.fill();
    context.stroke();
    const label = portrait ? (component ? 'subunit' : edge.label === 'phosphorylates' ? 'phos.' : edge.label) : edge.label;
    if (Math.hypot(b.x - a.x, b.y - a.y) < 20) continue;
    const x = (a.x + b.x) / 2;
    const middleY = (a.y + b.y) / 2;
    context.font = `${active ? '600 ' : ''}${portrait ? 10 : 12}px system-ui`;
    const textWidth = context.measureText(label).width;
    const y = [portrait ? 0 : -8, -24, 17].map(offset => middleY + offset).find(y =>
      nodes.every(({ point }) => Math.abs(point.x - x) >= (w + textWidth) / 2 + 3 || Math.abs(point.y - y) >= h / 2 + 8)
    );
    if (y === undefined) continue;
    context.fillStyle = '#fbfcfd';
    context.fillRect(x - textWidth / 2 - 2, y - 7, textWidth + 4, 14);
    context.fillStyle = '#203a53';
    context.fillText(label, x, y);
  }
  for (const { node, point } of nodes) {
    const active = node.id === selection.molecule || node.id === activeEdge?.from || node.id === activeEdge?.to;
    const color = node.kind === 'complex' ? ['#e6f1ec', '#477e6e'] : node.kind === 'protein' ? ['#edf4fa', '#7a9ab2'] : ['#f6f0e3', '#977345'];
    context.beginPath();
    context.roundRect(point.x - w / 2, point.y - h / 2, w, h, 7);
    context.fillStyle = color[0];
    context.fill();
    context.lineWidth = active ? 3 : 1.5;
    context.strokeStyle = active ? '#25486e' : color[1];
    context.stroke();
    context.font = `600 ${portrait ? 11 : 13}px system-ui`;
    context.fillStyle = '#1c344a';
    const words = node.label.split(' ');
    const rows = context.measureText(node.label).width > w - 8 && words.length > 1
      ? [words.slice(0, -1).join(' '), words.at(-1)!] : [node.label];
    rows.forEach((row, i) => context.fillText(row, point.x, point.y + (i - (rows.length - 1) / 2) * 14, w - 8));
  }
  return { lines, nodes, w, h };
}

export default function PathwaySpatial({ pathway, selection, choose }: {
  pathway: Pathway; selection: Selection; choose: (picked: Selection) => void;
}) {
  const canvas = useRef<HTMLCanvasElement>(null);
  const camera = useRef<Camera>({ ...initial });
  const hit = useRef<ReturnType<typeof paint>>();
  const pointer = useRef<{ x: number; y: number; moved: boolean }>();
  const redraw = () => { if (canvas.current) hit.current = paint(canvas.current, pathway, camera.current, selection); };
  const pan = (yaw: number, pitch: number) => {
    camera.current.yaw += yaw;
    camera.current.pitch = Math.max(-1, Math.min(1, camera.current.pitch + pitch));
    redraw();
  };
  useEffect(() => {
    if (!canvas.current) return;
    const observer = new ResizeObserver(redraw);
    observer.observe(canvas.current);
    redraw();
    return () => observer.disconnect();
  }, [pathway, selection]);

  return <div className="spatial-figure">
    <canvas ref={canvas} className="pathway-canvas spatial-canvas" role="img"
      aria-label={`${pathway.title} 3D pathway diagram`}
      onPointerDown={event => {
        if (event.button !== 0) return;
        pointer.current = { x: event.clientX, y: event.clientY, moved: false };
        event.currentTarget.setPointerCapture(event.pointerId);
      }} onPointerMove={event => {
        const start = pointer.current;
        if (!start) return;
        const x = event.clientX - start.x, y = event.clientY - start.y;
        if (!start.moved && Math.hypot(x, y) < 3) return;
        pointer.current = { x: event.clientX, y: event.clientY, moved: true };
        pan(x * .008, y * .008);
      }} onPointerCancel={() => { pointer.current = undefined; }}
      onPointerUp={event => {
        const tap = pointer.current && !pointer.current.moved;
        pointer.current = undefined;
        if (!tap || !hit.current) return;
        const rect = event.currentTarget.getBoundingClientRect();
        const x = event.clientX - rect.left, y = event.clientY - rect.top;
        const { nodes, lines, w, h } = hit.current;
        const node = [...nodes].reverse().find(item => Math.abs(item.point.x - x) <= w / 2 && Math.abs(item.point.y - y) <= h / 2);
        if (node) return choose({ molecule: node.node.id });
        const line = lines.find(({ a, b }) => {
          const dx = b.x - a.x, dy = b.y - a.y;
          const along = Math.max(0, Math.min(1, ((x - a.x) * dx + (y - a.y) * dy) / (dx * dx + dy * dy)));
          return Math.hypot(x - a.x - along * dx, y - a.y - along * dy) < 11;
        });
        if (line) choose({ step: line.edge.id });
      }} />
    <div className="spatial-controls" role="group" aria-label="Rotate pathway">
      <span>Drag to rotate</span>
      <button type="button" aria-label="Rotate left" onClick={() => pan(-.23, 0)}>←</button>
      <button type="button" aria-label="Rotate right" onClick={() => pan(.23, 0)}>→</button>
      <button type="button" aria-label="Tilt up" onClick={() => pan(0, -.2)}>↑</button>
      <button type="button" aria-label="Tilt down" onClick={() => pan(0, .2)}>↓</button>
      <button type="button" onClick={() => { camera.current = { ...initial }; redraw(); }}>Reset view</button>
    </div>
  </div>;
}
