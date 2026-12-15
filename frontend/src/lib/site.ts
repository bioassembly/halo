export const isPages = import.meta.env.PUBLIC_HALO_PAGES === 'true';

export function sitePath(path = '') {
  const base = import.meta.env.BASE_URL.replace(/\/?$/, '/');
  return base + path.replace(/^\/+/, '');
}

export function genePairPath(a = '', b = '') {
  const params = new URLSearchParams();
  if (a) params.set('a', a);
  if (b) params.set('b', b);
  return sitePath('compare/') + (params.size ? '?' + params : '');
}

export function atlasSelectionPath(ids: Iterable<string>, only: boolean, query = '') {
  const params = new URLSearchParams(query);
  params.set('view', 'atlas');
  params.delete('highlight');
  for (const id of ids) params.append('highlight', id);
  if (only) params.set('scope', 'highlighted');
  else params.delete('scope');
  return sitePath('?' + params);
}

export function entityPath(id: string, edge?: string, pmid?: string) {
  const fragment = !edge
    ? ''
    : (edge === 'risk-check' || edge === 'stress-test')
      ? '#risk-check'
      : '#record-' + encodeURIComponent(edge);
  const params = new URLSearchParams({ id });
  if (pmid) params.set('pmid', pmid);
  return sitePath('entity/?' + params + fragment);
}
