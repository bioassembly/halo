export interface GraphMLNode {
  id: string;
  symbol: string;
  entrez?: string;
  role?: string;
  predicted_state?: string;
  arm_a_state?: string;
  arm_b_state?: string;
  cellage_effect?: string;
  clinical_stage?: string;
}

export interface GraphMLEdge {
  source: string;
  target: string;
  source_layer: string;
  polarity?: string;
  mechanisms?: string;
  residues?: string;
  pmids?: string;
  arm?: string;
}

function escapeXml(value: string): string {
  return value
    .replaceAll('&', '&amp;')
    .replaceAll('<', '&lt;')
    .replaceAll('>', '&gt;')
    .replaceAll('"', '&quot;')
    .replaceAll("'", '&apos;');
}

export function buildSubnetworkGraphML(
  graphId: string,
  nodes: GraphMLNode[],
  edges: GraphMLEdge[],
  directed = true,
): string {
  const lines: string[] = [
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<graphml xmlns="http://graphml.graphdrawing.org/xmlns" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://graphml.graphdrawing.org/xmlns http://graphml.graphdrawing.org/xmlns/1.0/graphml.xsd">',
    '  <key id="n_symbol" for="node" attr.name="symbol" attr.type="string"/>',
    '  <key id="n_entrez" for="node" attr.name="ncbi_gene_id" attr.type="string"/>',
    '  <key id="n_role" for="node" attr.name="role" attr.type="string"/>',
    '  <key id="n_state" for="node" attr.name="predicted_state" attr.type="string"/>',
    '  <key id="n_arm_a" for="node" attr.name="arm_a_state" attr.type="string"/>',
    '  <key id="n_arm_b" for="node" attr.name="arm_b_state" attr.type="string"/>',
    '  <key id="n_cellage" for="node" attr.name="cellage_effect" attr.type="string"/>',
    '  <key id="n_clinical" for="node" attr.name="clinical_stage" attr.type="string"/>',
    '  <key id="e_layer" for="edge" attr.name="source_layer" attr.type="string"/>',
    '  <key id="e_polarity" for="edge" attr.name="polarity" attr.type="string"/>',
    '  <key id="e_mech" for="edge" attr.name="mechanisms" attr.type="string"/>',
    '  <key id="e_res" for="edge" attr.name="residues" attr.type="string"/>',
    '  <key id="e_pmids" for="edge" attr.name="pmids" attr.type="string"/>',
    '  <key id="e_arm" for="edge" attr.name="arm" attr.type="string"/>',
    `  <graph id="${escapeXml(graphId)}" edgedefault="${directed ? 'directed' : 'undirected'}">`,
  ];

  const seenNodes = new Set<string>();
  for (const node of nodes) {
    if (seenNodes.has(node.id)) continue;
    seenNodes.add(node.id);
    lines.push(`    <node id="${escapeXml(node.id)}">`);
    lines.push(`      <data key="n_symbol">${escapeXml(node.symbol)}</data>`);
    if (node.entrez) lines.push(`      <data key="n_entrez">${escapeXml(node.entrez)}</data>`);
    if (node.role) lines.push(`      <data key="n_role">${escapeXml(node.role)}</data>`);
    if (node.predicted_state) lines.push(`      <data key="n_state">${escapeXml(node.predicted_state)}</data>`);
    if (node.arm_a_state) lines.push(`      <data key="n_arm_a">${escapeXml(node.arm_a_state)}</data>`);
    if (node.arm_b_state) lines.push(`      <data key="n_arm_b">${escapeXml(node.arm_b_state)}</data>`);
    if (node.cellage_effect) lines.push(`      <data key="n_cellage">${escapeXml(node.cellage_effect)}</data>`);
    if (node.clinical_stage) lines.push(`      <data key="n_clinical">${escapeXml(node.clinical_stage)}</data>`);
    lines.push('    </node>');
  }

  let edgeIndex = 0;
  for (const edge of edges) {
    if (!seenNodes.has(edge.source) || !seenNodes.has(edge.target)) continue;
    edgeIndex += 1;
    lines.push(`    <edge id="e${edgeIndex}" source="${escapeXml(edge.source)}" target="${escapeXml(edge.target)}">`);
    lines.push(`      <data key="e_layer">${escapeXml(edge.source_layer)}</data>`);
    if (edge.polarity) lines.push(`      <data key="e_polarity">${escapeXml(edge.polarity)}</data>`);
    if (edge.mechanisms) lines.push(`      <data key="e_mech">${escapeXml(edge.mechanisms)}</data>`);
    if (edge.residues) lines.push(`      <data key="e_res">${escapeXml(edge.residues)}</data>`);
    if (edge.pmids) lines.push(`      <data key="e_pmids">${escapeXml(edge.pmids)}</data>`);
    if (edge.arm) lines.push(`      <data key="e_arm">${escapeXml(edge.arm)}</data>`);
    lines.push('    </edge>');
  }

  lines.push('  </graph>', '</graphml>', '');
  return lines.join('\n');
}
