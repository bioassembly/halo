export const isPages = import.meta.env.PUBLIC_HALO_PAGES === 'true';

export function sitePath(path = '') {
  const base = import.meta.env.BASE_URL.replace(/\/?$/, '/');
  return base + path.replace(/^\/+/, '');
}

export function entityPath(id: string, edge?: string) {
  const fragment = edge ? '#record-' + encodeURIComponent(edge) : '';
  return sitePath('entity/?id=' + encodeURIComponent(id) + fragment);
}
