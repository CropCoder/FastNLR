/* FastNLR static website shared interactions.
 * Author: Jiwen Zhao (https://github.com/CropCoder)
 * Date: 2026-12-17
 * Purpose: navigation, documentation sidebar, anchor scrolling, reveal and copy controls.
 */

(function () {
  'use strict';

  document.documentElement.classList.add('js');

  var reducedMotion = window.matchMedia
    ? window.matchMedia('(prefers-reduced-motion: reduce)')
    : { matches: false };

  function onReady(callback) {
    if (document.readyState === 'loading') {
      document.addEventListener('DOMContentLoaded', callback);
    } else {
      callback();
    }
  }

  function safeDecode(value) {
    try {
      return decodeURIComponent(value);
    } catch (error) {
      return value;
    }
  }

  function requestFrame(callback) {
    if (window.requestAnimationFrame) {
      window.requestAnimationFrame(callback);
    } else {
      window.setTimeout(callback, 16);
    }
  }

  onReady(function () {
    var nav = document.getElementById('nav');
    var navInner = nav ? nav.querySelector('.nav-inner') : null;
    var navSectionLinks = nav
      ? Array.prototype.slice.call(
          nav.querySelectorAll('.nav-links a[href^="#"], .mobile-menu a[href^="#"]')
        )
      : [];
    var navSections = Array.prototype.slice.call(
      document.querySelectorAll('header[id], section[id]')
    );
    var mobileMenu = document.getElementById('mobileMenu');
    var burger = document.getElementById('burger');

    var docsHeader = document.querySelector('.docs-header');
    var docsSidebar = document.getElementById('docsSidebar');
    var docsOverlay = document.getElementById('docsOverlay');
    var docsToggle = document.getElementById('docsMenuToggle');
    var docsLinks = docsSidebar
      ? Array.prototype.slice.call(
          docsSidebar.querySelectorAll('.docs-nav a[href^="#"]')
        )
      : [];
    var docsSections = Array.prototype.slice.call(
      document.querySelectorAll('.docs-section[id]')
    );

    var ticking = false;

    function setMobileMenu(open) {
      if (!mobileMenu || !burger) return;
      mobileMenu.classList.toggle('open', open);
      mobileMenu.setAttribute('aria-hidden', String(!open));
      burger.setAttribute('aria-expanded', String(open));
      burger.setAttribute('aria-label', open ? 'Close navigation' : 'Open navigation');
      document.body.classList.toggle(
        'nav-menu-open',
        Boolean(open) && window.innerWidth <= 960
      );
    }

    function setDocsSidebar(open) {
      if (!docsSidebar) return;
      docsSidebar.classList.toggle('open', open);
      if (docsOverlay) docsOverlay.classList.toggle('open', open);
      if (docsToggle) {
        docsToggle.setAttribute('aria-expanded', String(open));
        docsToggle.setAttribute(
          'aria-label',
          open ? 'Close documentation navigation' : 'Open documentation navigation'
        );
      }
      if (window.innerWidth <= 980) {
        docsSidebar.setAttribute('aria-hidden', String(!open));
      } else {
        docsSidebar.removeAttribute('aria-hidden');
      }
      document.body.classList.toggle(
        'docs-menu-open',
        Boolean(open) && window.innerWidth <= 980
      );
    }

    function headerOffset() {
      var height = docsHeader
        ? docsHeader.offsetHeight
        : navInner
          ? navInner.offsetHeight
          : 64;
      return height + 16;
    }

    function scrollToHash(hash, smooth) {
      if (!hash || hash === '#') {
        window.scrollTo({ top: 0, behavior: 'auto' });
        return true;
      }
      var id = safeDecode(hash.replace(/^#/, ''));
      var target = id ? document.getElementById(id) : null;
      if (!target) return false;

      var top = id === 'top'
        ? 0
        : target.getBoundingClientRect().top + window.scrollY - headerOffset();
      var behavior = smooth && !reducedMotion.matches ? 'smooth' : 'auto';

      if (behavior === 'auto') {
        var root = document.documentElement;
        var previousBehavior = root.style.scrollBehavior;
        root.style.scrollBehavior = 'auto';
        window.scrollTo({ top: Math.max(0, top), behavior: 'auto' });
        root.style.scrollBehavior = previousBehavior;
      } else {
        window.scrollTo({ top: Math.max(0, top), behavior: 'smooth' });
      }
      return true;
    }

    function updateNavActive() {
      if (!nav || !navSections.length) return;

      var marker = (navInner ? navInner.offsetHeight : 64) + 40;
      var currentId = navSections[0].id;
      navSections.forEach(function (section) {
        if (section.getBoundingClientRect().top <= marker) currentId = section.id;
      });
      if (
        window.innerHeight + window.scrollY >=
        document.documentElement.scrollHeight - 2
      ) {
        currentId = navSections[navSections.length - 1].id;
      }

      navSectionLinks.forEach(function (link) {
        if (link.getAttribute('href') === '#' + currentId) {
          link.setAttribute('aria-current', 'location');
        } else {
          link.removeAttribute('aria-current');
        }
      });
    }

    function updateDocsActive() {
      if (!docsSidebar || !docsSections.length) return;

      var marker = (docsHeader ? docsHeader.offsetHeight : 60) + 86;
      var currentId = docsSections[0].id;
      docsSections.forEach(function (section) {
        if (section.getBoundingClientRect().top <= marker) currentId = section.id;
      });
      if (window.scrollY < 120) currentId = docsSections[0].id;
      if (
        window.innerHeight + window.scrollY >=
        document.documentElement.scrollHeight - 2
      ) {
        currentId = docsSections[docsSections.length - 1].id;
      }

      docsLinks.forEach(function (link) {
        var active = link.getAttribute('href') === '#' + currentId;
        link.classList.toggle('active', active);
        if (active) {
          link.setAttribute('aria-current', 'location');
        } else {
          link.removeAttribute('aria-current');
        }
      });
    }

    function updatePageState() {
      if (nav) nav.classList.toggle('scrolled', window.scrollY > 12);
      updateNavActive();
      updateDocsActive();
    }

    function onScroll() {
      if (ticking) return;
      ticking = true;
      requestFrame(function () {
        updatePageState();
        ticking = false;
      });
    }

    if (burger) {
      burger.addEventListener('click', function (event) {
        event.stopPropagation();
        setMobileMenu(!(mobileMenu && mobileMenu.classList.contains('open')));
      });
    }
    if (mobileMenu) {
      Array.prototype.forEach.call(mobileMenu.querySelectorAll('a'), function (link) {
        link.addEventListener('click', function () {
          setMobileMenu(false);
        });
      });
    }

    if (docsToggle) {
      docsToggle.addEventListener('click', function (event) {
        event.stopPropagation();
        setDocsSidebar(!(docsSidebar && docsSidebar.classList.contains('open')));
      });
    }
    if (docsOverlay) {
      docsOverlay.addEventListener('click', function () {
        setDocsSidebar(false);
      });
    }

    document.addEventListener('click', function (event) {
      if (nav && !nav.contains(event.target)) {
        setMobileMenu(false);
      }
    });

    document.addEventListener('keydown', function (event) {
      if (event.key !== 'Escape') return;

      if (mobileMenu && mobileMenu.classList.contains('open')) {
        setMobileMenu(false);
        if (burger) burger.focus();
      }
      if (docsSidebar && docsSidebar.classList.contains('open')) {
        setDocsSidebar(false);
        if (docsToggle) docsToggle.focus();
      }
    });

    Array.prototype.forEach.call(
      document.querySelectorAll('a[href^="#"]'),
      function (link) {
        link.addEventListener('click', function (event) {
          var hash = link.getAttribute('href');
          if (!hash || hash === '#') return;
          var id = safeDecode(hash.slice(1));
          var target = id ? document.getElementById(id) : null;
          if (!target) return;

          event.preventDefault();
          setMobileMenu(false);
          setDocsSidebar(false);

          try {
            window.history.pushState(null, '', hash);
          } catch (error) {
            window.location.hash = hash;
          }
          scrollToHash(hash, true);
        });
      }
    );

    window.addEventListener('scroll', onScroll, { passive: true });
    window.addEventListener('resize', function () {
      if (window.innerWidth > 960) {
        setMobileMenu(false);
      }
      if (window.innerWidth > 980) {
        setDocsSidebar(false);
      }
      updatePageState();
    });
    window.addEventListener('popstate', function () {
      scrollToHash(window.location.hash, false);
    });
    window.addEventListener('hashchange', function () {
      scrollToHash(window.location.hash, false);
    });
    window.addEventListener('load', function () {
      if (window.location.hash) scrollToHash(window.location.hash, false);
      updatePageState();
    });

    if (window.location.hash) scrollToHash(window.location.hash, false);
    updatePageState();
    setMobileMenu(false);
    setDocsSidebar(false);

    // Progressive reveal: content is visible by default when JavaScript is unavailable.
    var revealEls = Array.prototype.slice.call(
      document.querySelectorAll('.reveal')
    );
    if ('IntersectionObserver' in window && revealEls.length) {
      var observer = new IntersectionObserver(
        function (entries) {
          entries.forEach(function (entry) {
            if (entry.isIntersecting) {
              entry.target.classList.add('in');
              observer.unobserve(entry.target);
            }
          });
        },
        { threshold: 0.12, rootMargin: '0px 0px -40px 0px' }
      );
      revealEls.forEach(function (el) { observer.observe(el); });
    } else {
      revealEls.forEach(function (el) { el.classList.add('in'); });
    }

    // Copy buttons for code blocks and other target elements.
    function fallbackCopy(text, success, failure) {
      var textarea = document.createElement('textarea');
      textarea.value = text;
      textarea.setAttribute('readonly', '');
      textarea.style.position = 'fixed';
      textarea.style.opacity = '0';
      document.body.appendChild(textarea);
      textarea.select();
      var copied = false;
      try {
        copied = document.execCommand('copy');
      } catch (error) {
        copied = false;
      }
      document.body.removeChild(textarea);
      if (copied) success(); else failure();
    }

    Array.prototype.forEach.call(
      document.querySelectorAll('.copy-btn[data-copy]'),
      function (button) {
        var labelNode = button.querySelector('.copy-label');
        var defaultLabel = labelNode ? labelNode.textContent : button.textContent;
        var defaultAriaLabel = button.getAttribute('aria-label');
        button.addEventListener('click', function () {
          var target = document.getElementById('code-' + button.dataset.copy);
          if (!target) return;
          var text = target.innerText || target.textContent || '';
          var showStatus = function (label, ariaLabel) {
            if (labelNode) {
              labelNode.textContent = label;
            } else {
              button.textContent = label;
            }
            if (defaultAriaLabel !== null) {
              button.setAttribute('aria-label', ariaLabel || label);
            }
            window.setTimeout(function () {
              if (labelNode) {
                labelNode.textContent = defaultLabel;
              } else {
                button.textContent = defaultLabel;
              }
              if (defaultAriaLabel !== null) {
                button.setAttribute('aria-label', defaultAriaLabel);
              }
            }, 1400);
          };
          var succeeded = function () { showStatus('Copied', 'Command copied'); };
          var failed = function () { showStatus('Copy failed', 'Copy failed'); };
          if (navigator.clipboard && navigator.clipboard.writeText) {
            navigator.clipboard.writeText(text).then(succeeded).catch(function () {
              fallbackCopy(text, succeeded, failed);
            });
          } else {
            fallbackCopy(text, succeeded, failed);
          }
        });
      }
    );

    // Footer easter egg: an ambient, non-linear particle flow field that
    // responds to the pointer and intensifies when the signal control is active.
    function initFooterParticles() {
      var footer = document.getElementById('footer');
      var canvas = document.getElementById('footerCanvas');
      var trigger = document.getElementById('footerSignal');
      if (!footer || !canvas || !trigger || !canvas.getContext) return;

      var ctx;
      try {
        ctx = canvas.getContext('2d');
      } catch (error) {
        return;
      }
      if (!ctx) return;

      var palette = [
        { rgb: '31, 107, 87', core: '#145140' },
        { rgb: '164, 119, 35', core: '#9a6b22' },
        { rgb: '100, 87, 170', core: '#5f5496' }
      ];
      var labelNode = trigger.querySelector('.signal-label');
      var sprites = palette.map(function (color) {
        var size = 64;
        var sprite = document.createElement('canvas');
        sprite.width = size;
        sprite.height = size;
        var spriteCtx;
        try {
          spriteCtx = sprite.getContext('2d');
        } catch (error) {
          return null;
        }
        if (!spriteCtx) return null;
        var gradient = spriteCtx.createRadialGradient(
          size / 2, size / 2, 0, size / 2, size / 2, size / 2
        );
        gradient.addColorStop(0, 'rgba(' + color.rgb + ', .90)');
        gradient.addColorStop(.18, 'rgba(' + color.rgb + ', .52)');
        gradient.addColorStop(.52, 'rgba(' + color.rgb + ', .13)');
        gradient.addColorStop(1, 'rgba(' + color.rgb + ', 0)');
        spriteCtx.fillStyle = gradient;
        spriteCtx.fillRect(0, 0, size, size);
        return sprite;
      });
      if (sprites.some(function (sprite) { return !sprite; })) return;

      var particles = [];
      var width = 0;
      var height = 0;
      var dpr = 1;
      var active = false;
      var inView = false;
      var hasEntered = false;
      var burst = 0;
      var frameHandle = 0;
      var lastTime = 0;
      var pointer = { x: 0, y: 0, inside: false };
      var raf = window.requestAnimationFrame
        ? window.requestAnimationFrame.bind(window)
        : function (callback) {
            return window.setTimeout(function () {
              callback(window.performance && window.performance.now
                ? window.performance.now()
                : Date.now());
            }, 16);
          };
      var caf = window.cancelAnimationFrame
        ? window.cancelAnimationFrame.bind(window)
        : window.clearTimeout.bind(window);

      function nowMs() {
        return window.performance && window.performance.now
          ? window.performance.now()
          : Date.now();
      }

      function countForSize() {
        return Math.max(28, Math.min(72, Math.round((width * height) / 7000)));
      }

      function createParticle(index) {
        var colorIndex = index % 9 === 0 ? 2 : (index % 5 === 0 ? 1 : 0);
        return {
          x: Math.random() * width,
          y: Math.random() * height,
          vx: (Math.random() - .5) * .14,
          vy: (Math.random() - .5) * .14,
          phase: Math.random() * Math.PI * 2,
          speed: .55 + Math.random() * .75,
          radius: .9 + Math.random() * 1.3,
          glow: 10 + Math.random() * 12,
          color: colorIndex
        };
      }

      function fieldAngle(x, y, time, phase) {
        var nx = width ? x / width : 0;
        var ny = height ? y / height : 0;
        return Math.sin(nx * 5.8 + ny * 2.4 + time * 0.00020 + phase) * 1.75
          + Math.cos(ny * 6.6 - nx * 2.8 - time * 0.00016) * 1.25
          + Math.sin((nx - ny) * 4.5 + time * 0.00011 + phase * .5) * .75;
      }

      function draw(time) {
        if (!width || !height) return;
        var energy = Math.max(active ? 1 : .38, burst);
        ctx.clearRect(0, 0, width, height);

        var pad = 12;
        for (var i = 0; i < particles.length; i += 1) {
          var p = particles[i];
          var angle = fieldAngle(p.x, p.y, time, p.phase);
          var flowSpeed = (.075 + energy * .17) * p.speed;
          p.vx += (Math.cos(angle) * flowSpeed - p.vx) * (.028 + energy * .018);
          p.vy += (Math.sin(angle) * flowSpeed - p.vy) * (.028 + energy * .018);
          p.vx += Math.cos(angle * 1.9 + time * .0005) * (.0014 + energy * .0022);
          p.vy += Math.sin(angle * 1.7 + time * .00045) * (.0014 + energy * .0022);

          if (pointer.inside) {
            var dx = p.x - pointer.x;
            var dy = p.y - pointer.y;
            var distance = Math.sqrt(dx * dx + dy * dy);
            if (distance > .01 && distance < 140) {
              var force = 1 - distance / 140;
              force = force * force * (.13 + energy * .25);
              p.vx += (dx / distance) * force;
              p.vy += (dy / distance) * force;
            }
          }

          p.x += p.vx * (.72 + energy * .86);
          p.y += p.vy * (.72 + energy * .86);

          if (p.x < pad) { p.x = pad; p.vx = Math.abs(p.vx) * .45; }
          if (p.x > width - pad) { p.x = width - pad; p.vx = -Math.abs(p.vx) * .45; }
          if (p.y < pad) { p.y = pad; p.vy = Math.abs(p.vy) * .45; }
          if (p.y > height - pad) { p.y = height - pad; p.vy = -Math.abs(p.vy) * .45; }
        }

        var threshold = 76 + energy * 44;
        var thresholdSquared = threshold * threshold;
        ctx.save();
        ctx.lineWidth = .75;
        for (i = 0; i < particles.length; i += 1) {
          var a = particles[i];
          for (var j = i + 1; j < particles.length; j += 1) {
            var b = particles[j];
            var ddx = a.x - b.x;
            var ddy = a.y - b.y;
            var distSquared = ddx * ddx + ddy * ddy;
            if (distSquared > thresholdSquared) continue;
            var dist = Math.sqrt(distSquared) || 1;
            var alpha = (1 - dist / threshold) * (.11 + energy * .17);
            if (alpha < .022) continue;
            var midX = (a.x + b.x) / 2;
            var midY = (a.y + b.y) / 2;
            var bend = Math.sin(time * .00038 + i * .8 + j * .45) * Math.min(18, dist * .16);
            var normalX = -ddy / dist;
            var normalY = ddx / dist;
            var lineColor = palette[(a.color + b.color) % palette.length].rgb;
            ctx.strokeStyle = 'rgba(' + lineColor + ', ' + alpha.toFixed(3) + ')';
            ctx.beginPath();
            ctx.moveTo(a.x, a.y);
            ctx.quadraticCurveTo(midX + normalX * bend, midY + normalY * bend, b.x, b.y);
            ctx.stroke();
          }
        }
        ctx.restore();

        ctx.save();
        for (i = 0; i < particles.length; i += 1) {
          var glowParticle = particles[i];
          var glowSize = glowParticle.glow * (.78 + energy * .42);
          ctx.globalAlpha = .20 + energy * .24;
          ctx.drawImage(
            sprites[glowParticle.color],
            glowParticle.x - glowSize / 2,
            glowParticle.y - glowSize / 2,
            glowSize,
            glowSize
          );
        }
        ctx.restore();

        ctx.save();
        for (i = 0; i < particles.length; i += 1) {
          var dot = particles[i];
          ctx.globalAlpha = .64 + energy * .28;
          ctx.fillStyle = palette[dot.color].core;
          ctx.beginPath();
          ctx.arc(dot.x, dot.y, dot.radius * (1 + energy * .32), 0, Math.PI * 2);
          ctx.fill();
        }
        ctx.restore();
      }

      function resize() {
        width = footer.clientWidth;
        height = footer.clientHeight;
        if (!width || !height) return;
        dpr = Math.min(window.devicePixelRatio || 1, 2);
        canvas.width = Math.round(width * dpr);
        canvas.height = Math.round(height * dpr);
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        var count = countForSize();
        if (particles.length !== count) {
          particles = [];
          for (var i = 0; i < count; i += 1) particles.push(createParticle(i));
        }
        draw(nowMs());
      }

      function updateTrigger() {
        var reduced = reducedMotion.matches;
        trigger.disabled = reduced;
        trigger.setAttribute('aria-pressed', String(!reduced && active));
        trigger.setAttribute(
          'aria-label',
          reduced
            ? 'Particle field paused for reduced motion'
            : active
              ? 'Deactivate footer particle field'
              : 'Activate footer particle field'
        );
        if (labelNode) {
          labelNode.textContent = reduced
            ? 'Motion reduced'
            : active
              ? 'Signal field active'
              : 'Activate signal field';
        }
      }

      function tick(time) {
        frameHandle = 0;
        if (!inView || document.hidden || reducedMotion.matches) return;
        var delta = lastTime ? Math.min(32, time - lastTime) : 16;
        lastTime = time;
        burst *= Math.exp(-delta / 1600);
        if (burst < .002) burst = 0;
        draw(time);
        frameHandle = raf(tick);
      }

      function start() {
        if (frameHandle || !inView || document.hidden || reducedMotion.matches) return;
        lastTime = 0;
        frameHandle = raf(tick);
      }

      function stop() {
        if (!frameHandle) return;
        caf(frameHandle);
        frameHandle = 0;
      }

      trigger.addEventListener('click', function () {
        active = !active;
        if (active) burst = 1;
        updateTrigger();
        if (inView) start();
        draw(nowMs());
      });

      footer.addEventListener('pointermove', function (event) {
        var rect = footer.getBoundingClientRect();
        pointer.x = event.clientX - rect.left;
        pointer.y = event.clientY - rect.top;
        pointer.inside = true;
      });
      footer.addEventListener('pointerleave', function () {
        pointer.inside = false;
      });
      document.addEventListener('visibilitychange', function () {
        if (!document.hidden && inView) start();
        else stop();
      });
      window.addEventListener('pagehide', stop);
      window.addEventListener('beforeunload', stop);
      window.addEventListener('resize', resize);

      if ('IntersectionObserver' in window) {
        var footerObserver = new IntersectionObserver(
          function (entries) {
            var entry = entries[entries.length - 1];
            inView = entry.isIntersecting;
            if (inView) {
              if (!hasEntered) {
                hasEntered = true;
                burst = 1;
              }
              start();
            } else {
              stop();
            }
          },
          { threshold: .08 }
        );
        footerObserver.observe(footer);
      } else {
        inView = true;
        hasEntered = true;
        burst = 1;
        start();
      }

      if (reducedMotion.addEventListener) {
        reducedMotion.addEventListener('change', function () {
          active = false;
          burst = 0;
          stop();
          updateTrigger();
          draw(nowMs());
          if (!reducedMotion.matches && inView) start();
        });
      } else if (reducedMotion.addListener) {
        reducedMotion.addListener(function () {
          active = false;
          burst = 0;
          stop();
          updateTrigger();
          draw(nowMs());
          if (!reducedMotion.matches && inView) start();
        });
      }

      updateTrigger();
      resize();
    }

    initFooterParticles();
  });
})();
