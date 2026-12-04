import { pathways, pathwayUrl, release } from '../lib/atlasPathways';

export default function PathwayMemberships({ entrez }: { entrez?: string }) {
  if (!entrez) return null;
  const memberships = pathways.filter(pathway => Object.hasOwn(pathway.genes, entrez));
  if (!memberships.length) return <p className="membership-note">No assignment in the selected Reactome pathways.</p>;
  return <details className="pathway-memberships">
    <summary>Reactome pathway memberships ({memberships.length})</summary>
    <ul>{memberships.map(pathway => <li key={pathway.id}>
      <a href={pathwayUrl(pathway.id)}>{pathway.name}</a>
    </li>)}</ul>
    <p>Release {release} includes parent pathways. <a href="https://reactome.org/download-data">Reactome assignments</a></p>
  </details>;
}
