import { useEffect, useRef, useState } from 'react';

export default function SupportModal() {
  const [open, setOpen] = useState(false);
  const [view, setView] = useState<'links' | 'dana'>('links');
  const [qrReady, setQrReady] = useState(false);
  const canvasRef = useRef<HTMLCanvasElement>(null);

  useEffect(() => {
    if (!open) return;
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') setOpen(false);
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [open]);

  useEffect(() => {
    if (!open || view !== 'dana') return;
    let cancelled = false;
    setQrReady(false);
    import('../lib/danaQrData')
      .then(async ({ DANA_QR_DATA }) => {
        if (cancelled) return;
        const b64 = DANA_QR_DATA.includes(',') ? DANA_QR_DATA.split(',')[1] : DANA_QR_DATA;
        const bin = atob(b64);
        const bytes = new Uint8Array(bin.length);
        for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
        const bitmap = await createImageBitmap(new Blob([bytes], { type: 'image/jpeg' }));
        if (cancelled || !canvasRef.current) {
          bitmap.close();
          return;
        }
        const canvas = canvasRef.current;
        const dpr = Math.min(window.devicePixelRatio || 1, 2);
        const cssW = 220;
        const cssH = Math.round((bitmap.height / bitmap.width) * cssW);
        canvas.width = Math.round(cssW * dpr);
        canvas.height = Math.round(cssH * dpr);
        canvas.style.width = `${cssW}px`;
        canvas.style.height = `${cssH}px`;
        const ctx = canvas.getContext('2d');
        if (ctx) {
          ctx.scale(dpr, dpr);
          ctx.drawImage(bitmap, 0, 0, cssW, cssH);
          setQrReady(true);
        }
        bitmap.close();
      })
      .catch(() => {});
    return () => { cancelled = true; };
  }, [open, view]);

  return <>
    <button
      type="button"
      className="support-trigger"
      onClick={() => { setView('links'); setOpen(true); }}
    >
      ☕ Be Supporter!
    </button>

    {open && (
      <div
        className="sup-backdrop"
        onClick={e => { if (e.target === e.currentTarget) setOpen(false); }}
      >
        <div
          className="sup-modal"
          role="dialog"
          aria-modal="true"
          aria-labelledby="halo-support-title"
        >
          <div className="sup-head">
            <div>
              <h2 id="halo-support-title">{view === 'dana' ? 'DANA QR' : 'Support HALO'}</h2>
              <p>
                {view === 'dana'
                  ? 'Scan this QR with your DANA app.'
                  : 'Your contribution helps keep HALO open, maintained and improving.'}
              </p>
            </div>
            <button
              type="button"
              className="sup-close"
              onClick={() => setOpen(false)}
              aria-label="Close support dialog"
            >
              x
            </button>
          </div>

          {view === 'links' ? (
            <div className="sup-grid">
              <a
                href="https://paypal.me/bioassembly"
                target="_blank"
                rel="noopener noreferrer"
                className="sup-card"
              >
                <span className="sup-badge sup-paypal" aria-hidden="true">PP</span>
                <strong>PayPal</strong>
                <small>paypal.me/bioassembly</small>
              </a>
              <a
                href="https://ko-fi.com/shiddhartaa"
                target="_blank"
                rel="noopener noreferrer"
                className="sup-card"
              >
                <span className="sup-badge sup-kofi" aria-hidden="true">☕</span>
                <strong>Ko-fi</strong>
                <small>ko-fi.com/shiddhartaa</small>
              </a>
              <button
                type="button"
                className="sup-card"
                onClick={() => setView('dana')}
              >
                <span className="sup-badge sup-dana" aria-hidden="true">D</span>
                <strong>DANA</strong>
                <small>Scan QR code</small>
              </button>
              <a
                href="https://liberapay.com/shiddharta/donate"
                target="_blank"
                rel="noopener noreferrer"
                className="sup-card"
              >
                <span className="sup-badge sup-lp" aria-hidden="true">💛</span>
                <strong>Liberapay</strong>
                <small>Recurring support</small>
              </a>
            </div>
          ) : (
            <div className="sup-dana-body">
              <div className="sup-canvas-wrap">
                <canvas
                  ref={canvasRef}
                  width={220}
                  height={221}
                  role="img"
                  aria-label="DANA QR Code"
                  data-qr-ready={qrReady ? 'true' : undefined}
                />
              </div>
              <p className="sup-thanks">Your support means a lot, thank you.</p>
              <button type="button" className="sup-back" onClick={() => setView('links')}>
                Back to support options
              </button>
            </div>
          )}
        </div>
      </div>
    )}
  </>;
}
