import { useEffect, useRef, useState } from 'react';
import { sitePath } from '../lib/site';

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
        const cssW = 224;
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
      <svg className="footer-ico" width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
        <path d="M17 8h1a4 4 0 0 1 0 8h-1" />
        <path d="M3 8h14v9a4 4 0 0 1-4 4H7a4 4 0 0 1-4-4Z" />
        <line x1="6" y1="2" x2="6" y2="4" />
        <line x1="10" y1="2" x2="10" y2="4" />
        <line x1="14" y1="2" x2="14" y2="4" />
      </svg>
      <span>Be Supporter!</span>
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
            <div className="sup-head-main">
              {view === 'dana' && (
                <button
                  type="button"
                  className="sup-icon-btn"
                  onClick={() => setView('links')}
                  aria-label="Back to support options"
                  title="Back"
                >
                  <svg width="17" height="17" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
                    <path d="M15 18l-6-6 6-6" />
                  </svg>
                </button>
              )}
              <div>
                <h2 id="halo-support-title">{view === 'dana' ? 'DANA QR' : 'Support HALO'}</h2>
                <p>
                  {view === 'dana'
                    ? 'Scan this QR code with your DANA app.'
                    : 'Your contribution helps keep HALO open, maintained, and free to use.'}
                </p>
              </div>
            </div>
            <button
              type="button"
              className="sup-icon-btn sup-close"
              onClick={() => setOpen(false)}
              aria-label="Close support dialog"
            >
              <svg width="17" height="17" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
                <path d="M18 6 6 18" />
                <path d="m6 6 12 12" />
              </svg>
            </button>
          </div>

          {view === 'links' ? (
            <div className="sup-list">
              <a
                href="https://paypal.me/bioassembly"
                target="_blank"
                rel="noopener noreferrer"
                className="sup-row"
              >
                <span className="sup-medallion sup-paypal" aria-hidden="true">
                  <img src={sitePath('support/paypal.png')} alt="" width="23" height="23" />
                </span>
                <span className="sup-meta">
                  <strong>PayPal</strong>
                  <small>One-time or monthly via paypal.me</small>
                </span>
                <svg className="sup-arrow" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
                  <path d="M7 17 17 7" />
                  <path d="M7 7h10v10" />
                </svg>
              </a>

              <a
                href="https://ko-fi.com/shiddhartaa"
                target="_blank"
                rel="noopener noreferrer"
                className="sup-row"
              >
                <span className="sup-medallion sup-kofi" aria-hidden="true">
                  <img src={sitePath('support/ko-fi.png')} alt="" width="27" height="22" />
                </span>
                <span className="sup-meta">
                  <strong>Ko-fi</strong>
                  <small>Buy a coffee at ko-fi.com</small>
                </span>
                <svg className="sup-arrow" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
                  <path d="M7 17 17 7" />
                  <path d="M7 7h10v10" />
                </svg>
              </a>

              <button
                type="button"
                className="sup-row"
                onClick={() => setView('dana')}
              >
                <span className="sup-medallion sup-dana" aria-hidden="true">
                  <img src={sitePath('support/dana.png')} alt="" width="25" height="25" />
                </span>
                <span className="sup-meta">
                  <strong>DANA</strong>
                  <small>Scan QR code in the DANA app</small>
                </span>
                <svg className="sup-arrow" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
                  <path d="m9 18 6-6-6-6" />
                </svg>
              </button>

              <a
                href="https://liberapay.com/shiddharta/donate"
                target="_blank"
                rel="noopener noreferrer"
                className="sup-row"
              >
                <span className="sup-medallion sup-lp" aria-hidden="true">
                  <svg width="24" height="24" viewBox="0 0 24 24" fill="none" aria-hidden="true">
                    <circle cx="12" cy="12" r="11" fill="#f6c915" />
                    <path d="M12 17.4c-.3 0-.6-.1-.8-.3C8.5 14.8 6.8 13.1 6.8 10.9c0-1.7 1.3-3 3-3 1 0 1.8.5 2.2 1.2.4-.7 1.2-1.2 2.2-1.2 1.7 0 3 1.3 3 3 0 2.2-1.7 3.9-4.4 6.2-.2.2-.5.3-.8.3Z" fill="#fffdf5" />
                  </svg>
                </span>
                <span className="sup-meta">
                  <strong>Liberapay</strong>
                  <small>Recurring open-source support</small>
                </span>
                <svg className="sup-arrow" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true">
                  <path d="M7 17 17 7" />
                  <path d="M7 7h10v10" />
                </svg>
              </a>
            </div>
          ) : (
            <div className="sup-dana-body">
              <div className="sup-canvas-wrap">
                <canvas
                  ref={canvasRef}
                  width={224}
                  height={225}
                  role="img"
                  aria-label="DANA QR Code"
                  data-qr-ready={qrReady ? 'true' : undefined}
                />
              </div>
              <p className="sup-thanks">Your support means a lot. Thank you.</p>
            </div>
          )}
        </div>
      </div>
    )}
  </>;
}
