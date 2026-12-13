/* Progressive enhancement for SpaOmni's static/pkgdown homepage. */
(() => {
  const root = document.querySelector('.spaomni-home');
  if (!root) return;

  const dialog = document.querySelector('#so-figure-dialog');
  const img = document.querySelector('#so-dialog-image');
  const title = document.querySelector('#so-dialog-title');
  const original = document.querySelector('#so-dialog-original');
  const close = document.querySelector('#so-dialog-close');
  if (dialog && img && title && original && typeof dialog.showModal === 'function') {
    root.querySelectorAll('[data-expand]').forEach(link => {
      link.addEventListener('click', event => {
        if (event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
        event.preventDefault();
        img.src = link.href;
        img.alt = link.querySelector('img')?.alt || 'Expanded scientific figure';
        title.textContent = link.dataset.expand === 'framework' ? 'SpaOmni framework' : link.dataset.expand;
        original.href = link.href;
        dialog.showModal();
      });
    });
    close.addEventListener('click', () => dialog.close());
    dialog.addEventListener('click', event => { if (event.target === dialog) dialog.close(); });
    dialog.addEventListener('close', () => { img.removeAttribute('src'); });
  }

  const copyButton = document.querySelector('#so-copy-code');
  const copyCode = document.querySelector('#so-code-content');
  if (copyButton && copyCode) {
    copyButton.addEventListener('click', async () => {
      const content = copyCode.textContent;
      try {
        if (navigator.clipboard && window.isSecureContext) await navigator.clipboard.writeText(content);
        else {
          const temp = document.createElement('textarea');
          temp.value = content;
          temp.style.position = 'fixed';
          temp.style.opacity = '0';
          document.body.append(temp);
          temp.select();
          const success = document.execCommand('copy');
          temp.remove();
          if (!success) throw new Error('Copy not supported');
        }
        copyButton.textContent = 'Copied ✓';
      } catch (_) {
        copyButton.textContent = 'Select & copy';
        const selection = window.getSelection();
        const range = document.createRange();
        range.selectNodeContents(copyCode);
        selection.removeAllRanges();
        selection.addRange(range);
      }
      window.setTimeout(() => { copyButton.textContent = 'Copy code'; }, 1800);
    });
  }
})();
