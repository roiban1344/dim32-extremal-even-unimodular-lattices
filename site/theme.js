// Light, dark or the setting of the system, and the place of the popovers. Shared by the database and the top page of
// the host. Loaded in <head> without defer, so that a page is never first drawn in the other theme. The choice is kept
// in localStorage under "theme"; without an entry the page follows the system.
(() => {
  const root = document.documentElement, valid = t => t === 'light' || t === 'dark' ? t : 'system';
  const read = () => { try { return valid(localStorage.getItem('theme')); } catch { return 'system'; } }; // storage can be blocked
  const apply = t => { if (t === 'system') delete root.dataset.theme; else root.dataset.theme = t; };
  apply(read());
  document.addEventListener('DOMContentLoaded', () => {
    const menu = document.getElementById('theme-menu');
    const again = () => { const t = read(); apply(t); for (const r of menu.querySelectorAll('input')) r.checked = r.value === t; };
    again(); document.getElementById('theme').hidden = false;
    menu.addEventListener('change', e => {
      apply(e.target.value);
      try { if (e.target.value === 'system') localStorage.removeItem('theme'); else localStorage.setItem('theme', e.target.value); } catch { /* for this page only */ }
    });
    addEventListener('storage', again); // changed in another tab
    addEventListener('pageshow', e => { if (e.persisted) again(); }); // back to a page kept in memory
  });
  // A popover opens below the button that was pressed, inside the window: at its left edge, or at its right edge with data-align="end".
  let by;
  document.addEventListener('click', e => { by = e.target.closest?.('[popovertarget]') || by; }, true);
  document.addEventListener('toggle', e => {
    const p = e.target; if (e.newState !== 'open' || !by || by.getAttribute('popovertarget') !== p.id) return;
    const b = by.getBoundingClientRect(), w = p.offsetWidth, h = p.offsetHeight, room = root.clientWidth, gap = 6;
    const x = Math.max(8, Math.min(p.dataset.align === 'end' ? b.right - w : b.left, room - w - 8));
    const up = b.bottom + gap + h > innerHeight && b.top - gap - h > 0;
    p.style.left = x + scrollX + 'px'; p.style.top = (up ? b.top - gap - h : b.bottom + gap) + scrollY + 'px'; p.dataset.placed = '';
    (p.querySelector('input:checked, input') || p).focus({preventScroll: true});
  }, true);
})();
