window.MathJax = {
  tex: {
    inlineMath: [["\\(", "\\)"], ["$", "$"]],
    displayMath: [["\\[", "\\]"], ["$$", "$$"]],
    processEscapes: true,
    processEnvironments: true,
    packages: { "[+]": ["ams", "boldsymbol", "mathtools", "cancel", "color"] },
    tags: "ams",
    tagSide: "right",
    tagIndent: "0.8em",
    macros: {
      dd: "\\,\\mathrm{d}",
      pd: ["\\frac{\\partial #1}{\\partial #2}", 2],
      pdd: ["\\frac{\\partial^2 #1}{\\partial #2^2}", 2],
      DD: ["\\frac{\\mathrm{D} #1}{\\mathrm{D} t}", 1],
      uvec: "\\mathbf{u}",
      vvec: "\\mathbf{v}",
      xvec: "\\mathbf{x}",
      khat: "\\hat{\\mathbf{k}}",
      nhat: "\\hat{\\mathbf{n}}",
      gradh: "\\nabla_h",
      divh: "\\nabla_h \\cdot",
      laph: "\\nabla_h^2",
      Ro: "\\mathrm{Ro}",
      Fr: "\\mathrm{Fr}",
      Ek: "\\mathrm{Ek}",
      Bu: "\\mathrm{Bu}",
      Re: "\\mathrm{Re}",
      Ri: "\\mathrm{Ri}",
      CFL: "\\mathrm{CFL}",
      RPE: "\\mathrm{RPE}",
      APE: "\\mathrm{APE}"
    }
  },
  options: {
    ignoreHtmlClass: ".*|",
    processHtmlClass: "arithmatex"
  },
  svg: {
    fontCache: "none"
  }
};

document$.subscribe(() => {
  if (typeof MathJax !== "undefined" && MathJax.typesetPromise) {
    if (MathJax.startup && MathJax.startup.output && typeof MathJax.startup.output.clearCache === "function") {
      MathJax.startup.output.clearCache();
    }
    if (typeof MathJax.typesetClear === "function") {
      MathJax.typesetClear();
    }
    if (typeof MathJax.texReset === "function") {
      MathJax.texReset();
    }
    MathJax.typesetPromise();
  }
});
