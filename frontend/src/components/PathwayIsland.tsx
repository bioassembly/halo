import { useEffect, useState } from 'react';
import dataset from '../data/pathways.json';
import { entityPath, sitePath } from '../lib/site';
import PathwayFigure from './PathwayFigure';

type Pathway = (typeof dataset.pathways)[number];
type Selection = { step?: string; molecule?: string };
const reactome = (id: string) => `https://reactome.org/content/detail/${id}`;

export default function PathwayIsland() {
  const [pathway, setPathway] = useState<Pathway>(dataset.pathways[0]);
  const [selection, setSelection] = useState<Selection>({});
  const [ready, setReady] = useState(false);

  const choose = (next: Pathway, picked: Selection) => {
    setPathway(next);
    setSelection(picked);
    const url = new URL(location.href);
    url.searchParams.delete('view');
    url.searchParams.delete('diagram');
    for (const [key, value] of Object.entries({ pathway: next.id, step: picked.step, molecule: picked.molecule })) {
      if (value) url.searchParams.set(key, value);
      else url.searchParams.delete(key);
    }
    if (url.href !== location.href) history.pushState(null, '', url);
  };

  useEffect(() => {
    const restore = () => {
      const params = new URLSearchParams(location.search);
      const next = dataset.pathways.find(item => item.id === params.get('pathway')) ?? dataset.pathways[0];
      const step = next.edges.find(item => item.id === params.get('step'));
      const molecule = next.nodes.find(item => item.id === params.get('molecule'));
      const selection = step ? { step: step.id } : molecule ? { molecule: molecule.id } : {};
      setPathway(next);
      setSelection(selection);
    };
    restore();
    setReady(true);
    window.addEventListener('popstate', restore);
    return () => window.removeEventListener('popstate', restore);
  }, []);

  const nodes = new Map(pathway.nodes.map(node => [node.id, node]));
  const step = pathway.edges.find(edge => edge.id === selection.step);
  const molecule = selection.molecule ? nodes.get(selection.molecule) : undefined;
  const stepTitle = (edge: Pathway['edges'][number]) => ('title' in edge && edge.title)
    || `${nodes.get(edge.from)?.label} ${edge.label} ${nodes.get(edge.to)?.label}`;
  const relatedGenes = step ? [nodes.get(step.from), nodes.get(step.to)] : [molecule];
  return <section className="pathway-panel" aria-label="Pathway knowledge graph">
    <div className="pathway-toolbar">
      <div><h2>{pathway.title}</h2><p>{pathway.summary}</p></div>
      <div className="pathway-picker">
        <label htmlFor="pathway-picker">Pathway</label>
        <select id="pathway-picker" disabled={!ready} value={pathway.id} onChange={event => {
          const next = dataset.pathways.find(item => item.id === event.target.value);
          if (next) choose(next, {});
        }}>
          {dataset.pathways.map(item => <option key={item.id} value={item.id}>{item.title}</option>)}
        </select>
      </div>
    </div>
    <div className="pathway-workspace">
      <div className="pathway-figure">
        <PathwayFigure title={pathway.title} source={`Reactome ${dataset.source.release} (${pathway.reactome})`}
          nodes={pathway.nodes} edges={pathway.edges} active={step?.id ?? molecule?.id} flow titleOnPage={false}
          onNode={id => choose(pathway, { molecule: id })} onEdge={id => choose(pathway, { step: id })} />
        <a className="pathway-jump" href="#pathway-sources">Read sources ↓</a>
      </div>
      <section className="pathway-inspector" id="pathway-sources" aria-labelledby="pathway-sources-title">
        <h3 id="pathway-sources-title">Sources and studies</h3>
        <label htmlFor="pathway-step">Relationship</label>
        <select id="pathway-step" disabled={!ready} value={step?.id ?? ''} onChange={event => choose(pathway, { step: event.target.value || undefined })}>
          <option value="">Choose a relationship</option>
          {pathway.edges.map(edge => <option key={edge.id} value={edge.id}>{stepTitle(edge)}</option>)}
        </select>
        {step ? <div className="pathway-record" aria-live="polite">
          <h4>{stepTitle(step)}</h4><p>{step.summary}</p>
          <ul>
            <li><a href={reactome(step.reactome)}>Reactome {step.reactome}</a></li>
            {step.pmids.map(pmid => <li key={pmid}><a href={`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`}>PubMed {pmid}</a></li>)}
          </ul>
        </div> : <div className="pathway-record">
          {molecule ? <><h4>{molecule.label}</h4><ul>{pathway.edges.filter(edge => edge.from === molecule.id || edge.to === molecule.id)
            .map(edge => <li key={edge.id}><button type="button" onClick={() => choose(pathway, { step: edge.id })}>{stepTitle(edge)}</button></li>)}</ul></>
            : <p>Select a line in the diagram or choose a relationship to read its source.</p>}
        </div>}
        <ul className="pathway-genes">{dataset.pathways.flatMap(other => {
          const shared = other.id !== pathway.id && other.nodes.find(node => relatedGenes.some(related => related?.id === node.id));
          return shared ? [<li key={other.id}><a href={`?pathway=${other.id}&molecule=${shared.id}`}>{shared.label} in {other.title}</a></li>] : [];
        })}</ul>
        <ul className="pathway-genes">{relatedGenes.flatMap(node => node?.gene ? [<li key={node.id}>
          <a href={entityPath(node.gene)}>Gene page for {node.gene.slice(5).toUpperCase()}</a>
        </li>] : [])}</ul>
        <p className="pathway-source">Human pathway excerpt from <a href={reactome(pathway.reactome)}>Reactome release {dataset.source.release}</a>.</p>
        <p><a href={sitePath('?view=atlas&reactome=' + pathway.reactome)}>Explore the genes in this pathway</a></p>
        <a href={sitePath('data/pathways.json')} download="halo-pathways.json">Download pathway data</a>
      </section>
    </div>
  </section>;
}
