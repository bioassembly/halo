import { useState } from 'react';
import GeneEnrichWorkbench from './GeneEnrichWorkbench';
import LiveGuidePanel from './LiveGuidePanel';
import VcfAnalyzerPanel from './VcfAnalyzerPanel';

type AnalyzeTool = 'vcf' | 'guide' | 'rna';

const TOOLS: { id: AnalyzeTool; label: string }[] = [
  { id: 'vcf', label: 'Variants & CpGs' },
  { id: 'guide', label: 'Live Guide Designer' },
  { id: 'rna', label: 'RNA-seq & Gene List' },
];

function readInitialTool(): AnalyzeTool {
  if (typeof window === 'undefined') return 'vcf';
  const params = new URLSearchParams(window.location.search);
  const explicit = params.get('tool');
  if (explicit === 'vcf' || explicit === 'guide' || explicit === 'rna') return explicit;
  // Preserve legacy deep links that pass gene lists directly into /enrich/
  if (params.has('genes') || params.has('up') || params.has('down') || params.get('mode') === 'signature') {
    return 'rna';
  }
  return 'vcf';
}

export default function AnalyzeWorkbench() {
  const [tool, setTool] = useState<AnalyzeTool>(readInitialTool);

  const switchTool = (next: AnalyzeTool) => {
    setTool(next);
    if (typeof window !== 'undefined') {
      const url = new URL(window.location.href);
      url.searchParams.set('tool', next);
      window.history.replaceState({}, '', url.toString());
    }
  };

  return (
    <div>
      <div className="an-top-tabs" role="tablist" aria-label="Local genomics analysis tools">
        {TOOLS.map((t) => (
          <button
            key={t.id}
            type="button"
            role="tab"
            aria-selected={tool === t.id}
            onClick={() => switchTool(t.id)}
          >
            {t.label}
          </button>
        ))}
      </div>

      {tool === 'vcf' && <VcfAnalyzerPanel />}
      {tool === 'guide' && <LiveGuidePanel />}
      {tool === 'rna' && <GeneEnrichWorkbench />}
    </div>
  );
}
