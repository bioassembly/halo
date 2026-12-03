export const isPages = import.meta.env.PUBLIC_HALO_PAGES === 'true';

export function sitePath(path = '') {
  const base = import.meta.env.BASE_URL.replace(/\/?$/, '/');
  return base + path.replace(/^\/+/, '');
}

export function entityPath(id: string, edge?: string, pmid?: string) {
  const fragment = edge ? '#record-' + encodeURIComponent(edge) : '';
  const params = new URLSearchParams({ id });
  if (pmid) params.set('pmid', pmid);
  return sitePath('entity/?' + params + fragment);
}
