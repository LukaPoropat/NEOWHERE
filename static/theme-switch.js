// VENDORED from LukaPoropat.github.io assets/js/site.js -- the theme switch
// only, keep in sync with it. NEOWHERE is English-only, so there is no
// language switch, and it does not load Font Awesome, so the sun and moon are
// drawn as inline SVG instead of <i class="fa-solid ...">. Everything that
// matters for carrying a choice between the two is identical: the
// localStorage key 'theme', the data-theme attribute on <html>, the
// nasa <-> dark cycle and the ?theme= preview.
//
// A file rather than an inline <script>, like theme-init.js, so a CSP of
// script-src 'self' does not have to make an exception for it.
(function () {
	'use strict';

	var html = document.documentElement;
	var T = { toDark: 'Switch to dark theme', toLight: 'Switch to light theme' };
	var SVG = 'http://www.w3.org/2000/svg';

	// Theme switch in the top-right corner: the NASA theme is native for every visitor;
	// dark only when they switch to it (remembered per browser). The <head> of each page sets
	// data-theme before paint; ?theme=light / ?theme=logbook preview the other looks.
	var stored = function () { try { return localStorage.getItem('theme'); } catch (e) { return null; } };
	var forced = new URLSearchParams(location.search).get('theme');
	if (!html.dataset.theme) html.dataset.theme = forced || stored() || 'nasa';

	// Built with DOM calls rather than innerHTML, so nothing here is parsed as markup.
	function icon(dark) {
		var svg = document.createElementNS(SVG, 'svg');
		svg.setAttribute('viewBox', '0 0 24 24');
		svg.setAttribute('width', '1.05em');
		svg.setAttribute('height', '1.05em');
		svg.setAttribute('aria-hidden', 'true');
		svg.setAttribute('focusable', 'false');
		if (dark) {
			// sun: shown while dark is on, to switch back to light
			var c = document.createElementNS(SVG, 'circle');
			c.setAttribute('cx', '12'); c.setAttribute('cy', '12'); c.setAttribute('r', '4.6');
			c.setAttribute('fill', 'currentColor');
			svg.appendChild(c);
			var rays = document.createElementNS(SVG, 'path');
			rays.setAttribute('d', 'M12 1.5v3M12 19.5v3M1.5 12h3M19.5 12h3M4.6 4.6l2.1 2.1M17.3 17.3l2.1 2.1M4.6 19.4l2.1-2.1M17.3 6.7l2.1-2.1');
			rays.setAttribute('stroke', 'currentColor');
			rays.setAttribute('stroke-width', '2.2');
			rays.setAttribute('stroke-linecap', 'round');
			rays.setAttribute('fill', 'none');
			svg.appendChild(rays);
		} else {
			// moon: shown while light is on, to switch to dark
			var m = document.createElementNS(SVG, 'path');
			m.setAttribute('d', 'M21 13.2A9 9 0 1 1 10.8 3a7.2 7.2 0 0 0 10.2 10.2z');
			m.setAttribute('fill', 'currentColor');
			svg.appendChild(m);
		}
		return svg;
	}

	var btn = document.createElement('button');
	btn.type = 'button';
	btn.className = 'theme-toggle';
	function paint() {
		var isDark = html.dataset.theme === 'dark';
		btn.replaceChildren(icon(isDark));
		btn.setAttribute('aria-label', isDark ? T.toLight : T.toDark);
		btn.title = btn.getAttribute('aria-label');
	}
	btn.addEventListener('click', function () {
		var next = html.dataset.theme === 'dark' ? 'nasa' : 'dark';
		html.dataset.theme = next;
		html.style.colorScheme = next === 'dark' ? 'dark' : 'light';
		try { localStorage.setItem('theme', next); } catch (e) { /* private mode */ }
		paint();
	});
	paint();
	document.body.appendChild(btn);
})();
