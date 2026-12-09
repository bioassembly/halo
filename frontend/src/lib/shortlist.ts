export interface ShortlistGene {
  id: string;
  symbol: string;
}

const STORAGE_KEY = 'halo.shortlist.v1';
const EVENT_NAME = 'halo:shortlist-changed';

export function readShortlist(): ShortlistGene[] {
  if (typeof window === 'undefined') return [];
  try {
    const raw = window.localStorage.getItem(STORAGE_KEY);
    if (!raw) return [];
    const parsed = JSON.parse(raw);
    if (!Array.isArray(parsed)) return [];
    return parsed.filter(
      (item): item is ShortlistGene =>
        item && typeof item.id === 'string' && typeof item.symbol === 'string' && item.id.length > 0 && item.symbol.length > 0,
    );
  } catch {
    return [];
  }
}

function writeShortlist(items: ShortlistGene[]): ShortlistGene[] {
  if (typeof window !== 'undefined') {
    try {
      window.localStorage.setItem(STORAGE_KEY, JSON.stringify(items));
    } catch {
      // Ignore storage quota / privacy mode errors cleanly.
    }
    window.dispatchEvent(new CustomEvent(EVENT_NAME, { detail: items }));
  }
  return items;
}

export function isShortlisted(id: string): boolean {
  return readShortlist().some(item => item.id === id);
}

export function toggleShortlistGene(gene: ShortlistGene): ShortlistGene[] {
  const current = readShortlist();
  const exists = current.some(item => item.id === gene.id);
  const next = exists
    ? current.filter(item => item.id !== gene.id)
    : [...current, { id: gene.id, symbol: gene.symbol }];
  return writeShortlist(next);
}

export function removeShortlistGene(id: string): ShortlistGene[] {
  return writeShortlist(readShortlist().filter(item => item.id !== id));
}

export function clearShortlist(): ShortlistGene[] {
  return writeShortlist([]);
}

export function subscribeShortlist(callback: (items: ShortlistGene[]) => void): () => void {
  if (typeof window === 'undefined') return () => {};
  const onCustom = (ev: Event) => {
    const detail = (ev as CustomEvent<ShortlistGene[]>).detail;
    callback(Array.isArray(detail) ? detail : readShortlist());
  };
  const onStorage = (ev: StorageEvent) => {
    if (ev.key === STORAGE_KEY) callback(readShortlist());
  };
  window.addEventListener(EVENT_NAME, onCustom);
  window.addEventListener('storage', onStorage);
  return () => {
    window.removeEventListener(EVENT_NAME, onCustom);
    window.removeEventListener('storage', onStorage);
  };
}
