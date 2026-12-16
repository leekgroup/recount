
<!-- README.md is generated from README.Rmd. Please edit that file -->

# recount <img src="man/figures/logo.png" align="right" width="400px" />

<!-- badges: start -->

[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![Bioc release
status](http://www.bioconductor.org/shields/build/release/bioc/recount.svg)](https://bioconductor.org/checkResults/release/bioc-LATEST/recount)
[![Bioc devel
status](http://www.bioconductor.org/shields/build/devel/bioc/recount.svg)](https://bioconductor.org/checkResults/devel/bioc-LATEST/recount)
[![R-universe
checks](https://bioc.r-universe.dev/recount/badges/checks)](https://bioc.r-universe.dev/recount)
[![Bioc downloads
rank](https://bioconductor.org/shields/downloads/release/recount.svg)](http://bioconductor.org/packages/stats/bioc/recount/)
[![Bioc
support](https://bioconductor.org/shields/posts/recount.svg)](https://support.bioconductor.org/tag/recount)
[![Bioc
history](https://bioconductor.org/shields/years-in-bioc/recount.svg)](https://bioconductor.org/packages/release/bioc/html/recount.html#since)
[![Bioc last
commit](https://bioconductor.org/shields/lastcommit/devel/bioc/recount.svg)](http://bioconductor.org/checkResults/devel/bioc-LATEST/recount/)
[![Bioc
dependencies](https://bioconductor.org/shields/dependencies/release/recount.svg)](https://bioconductor.org/packages/release/bioc/html/recount.html#since)
[![Codecov test
coverage](https://codecov.io/gh/leekgroup/recount/branch/devel/graph/badge.svg)](https://codecov.io/gh/leekgroup/recount?branch=devel)
[![R build
status](https://github.com/leekgroup/recount/actions/workflows/check-bioc.yml/badge.svg)](https://github.com/leekgroup/recount/actions/workflows/check-bioc.yml)
[![r-universe](https://github.com/leekgroup/recount/actions/workflows/r-universe.yml/badge.svg)](https://github.com/leekgroup/recount/actions/workflows/r-universe.yml)
[![GitHub
issues](https://img.shields.io/github/issues/leekgroup/recount)](https://github.com/leekgroup/recount/issues)
[![GitHub
pulls](https://img.shields.io/github/issues-pr/leekgroup/recount)](https://github.com/leekgroup/recount/pulls)
<!-- badges: end -->

Explore and download data from the recount project available at the
[recount2 website](https://jhubiostatistics.shinyapps.io/recount/).
Using the `recount` package you can download
*RangedSummarizedExperiment* objects at the gene, exon or exon-exon
junctions level, the raw counts, the phenotype metadata used, the urls
to the sample coverage bigWig files or the mean coverage bigWig file for
a particular study. The *RangedSummarizedExperiment* objects can be used
by different packages for performing differential expression analysis.
Using [derfinder](http://bioconductor.org/packages/derfinder) you can
perform annotation-agnostic differential expression analyses with the
data from the recount project.

## Documentation

For more information about `recount` check the vignettes [through
Bioconductor](http://bioconductor.org/packages/recount) or at the
[documentation website](http://leekgroup.github.io/recount).

## Installation instructions

Get the latest stable `R` release from
[CRAN](http://cran.r-project.org/). Then install `recount` from
[Bioconductor](http://bioconductor.org/) using the following code:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("recount")
```

## Citation

Below is the citation output from using `citation('recount')` in R.
Please run this yourself to check for any updates on how to cite
**recount**.

``` r
print(citation("recount"), bibtex = TRUE)
#> To cite package 'recount' in publications use:
#> 
#>   Collado-Torres L, Nellore A, Kammers K, Ellis SE, Taub MA, Hansen KD,
#>   Jaffe AE, Langmead B, Leek JT (2017). "Reproducible RNA-seq analysis
#>   using recount2." _Nature Biotechnology_. doi:10.1038/nbt.3838
#>   <https://doi.org/10.1038/nbt.3838>,
#>   <http://www.nature.com/nbt/journal/v35/n4/full/nbt.3838.html>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {Reproducible RNA-seq analysis using recount2},
#>     author = {Leonardo Collado-Torres and Abhinav Nellore and Kai Kammers and Shannon E. Ellis and Margaret A. Taub and Kasper D. Hansen and Andrew E. Jaffe and Ben Langmead and Jeffrey T. Leek},
#>     year = {2017},
#>     journal = {Nature Biotechnology},
#>     doi = {10.1038/nbt.3838},
#>     url = {http://www.nature.com/nbt/journal/v35/n4/full/nbt.3838.html},
#>   }
#> 
#>   Collado-Torres L, Nellore A, Jaffe AE (2017). "recount workflow:
#>   Accessing over 70,000 human RNA-seq samples with Bioconductor
#>   [version 1; referees: 1 approved, 2 approved with reservations]."
#>   _F1000Research_. doi:10.12688/f1000research.12223.1
#>   <https://doi.org/10.12688/f1000research.12223.1>,
#>   <https://f1000research.com/articles/6-1558/v1>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {recount workflow: Accessing over 70,000 human RNA-seq samples with Bioconductor [version 1; referees: 1 approved, 2 approved with reservations]},
#>     author = {Leonardo Collado-Torres and Abhinav Nellore and Andrew E. Jaffe},
#>     year = {2017},
#>     journal = {F1000Research},
#>     doi = {10.12688/f1000research.12223.1},
#>     url = {https://f1000research.com/articles/6-1558/v1},
#>   }
#> 
#>   Ellis SE, Collado-Torres L, Jaffe AE, Leek JT (2018). "Improving the
#>   value of public RNA-seq expression data by phenotype prediction."
#>   _Nucl. Acids Res._. doi:10.1093/nar/gky102
#>   <https://doi.org/10.1093/nar/gky102>,
#>   <https://doi.org/10.1093/nar/gky102>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {Improving the value of public RNA-seq expression data by phenotype prediction},
#>     author = {Shannon E. Ellis and Leonardo Collado-Torres and Andrew E. Jaffe and Jeffrey T. Leek},
#>     year = {2018},
#>     journal = {Nucl. Acids Res.},
#>     doi = {10.1093/nar/gky102},
#>     url = {https://doi.org/10.1093/nar/gky102},
#>   }
#> 
#>   Collado-Torres L, Nellore A, Kammers K, Ellis SE, Taub MA, Hansen KD,
#>   Jaffe AE, Langmead B, Leek JT (2023). _Explore and download data from
#>   the recount project_. doi:10.18129/B9.bioc.recount
#>   <https://doi.org/10.18129/B9.bioc.recount>,
#>   https://github.com/leekgroup/recount - R package version 1.27.0,
#>   <http://www.bioconductor.org/packages/recount>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Manual{,
#>     title = {Explore and download data from the recount project},
#>     author = {Leonardo Collado-Torres and Abhinav Nellore and Kai Kammers and Shannon E. Ellis and Margaret A. Taub and Kasper D. Hansen and Andrew E. Jaffe and Ben Langmead and Jeffrey T. Leek},
#>     year = {2023},
#>     url = {http://www.bioconductor.org/packages/recount},
#>     note = {https://github.com/leekgroup/recount - R package version 1.27.0},
#>     doi = {10.18129/B9.bioc.recount},
#>   }
#> 
#>   Frazee AC, Langmead B, Leek JT (2011). "ReCount: A multi-experiment
#>   resource of analysis-ready RNA-seq gene count datasets." _BMC
#>   Bioinformatics_. doi:10.1186/1471-2105-12-449
#>   <https://doi.org/10.1186/1471-2105-12-449>,
#>   <https://doi.org/10.1186/1471-2105-12-449>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {ReCount: A multi-experiment resource of analysis-ready RNA-seq gene count datasets},
#>     author = {Alyssa C. Frazee and Ben Langmead and Jeffrey T. Leek},
#>     year = {2011},
#>     journal = {BMC Bioinformatics},
#>     doi = {10.1186/1471-2105-12-449},
#>     url = {https://doi.org/10.1186/1471-2105-12-449},
#>   }
#> 
#>   Razmara A, Ellis SE, Sokolowski DJ, Davis S, Wilson MD, Leek JT,
#>   Jaffe AE, Collado-Torres L (2019). "recount-brain: a curated
#>   repository of human brain RNA-seq datasets metadata." _bioRxiv_.
#>   doi:10.1101/618025 <https://doi.org/10.1101/618025>,
#>   <https://doi.org/10.1101/618025>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {recount-brain: a curated repository of human brain RNA-seq datasets metadata},
#>     author = {Ashkaun Razmara and Shannon E. Ellis and Dustin J. Sokolowski and Sean Davis and Michael D. Wilson and Jeffrey T. Leek and Andrew E. Jaffe and Leonardo Collado-Torres},
#>     year = {2019},
#>     journal = {bioRxiv},
#>     doi = {10.1101/618025},
#>     url = {https://doi.org/10.1101/618025},
#>   }
#> 
#>   Imada E, Sanchez DF, Collado-Torres L, Wilks C, Matam T, Dinalankara
#>   W, Stupnikov A, Lobo-Pereira F, Yip C, Yasuzawa K, Kondo N, Itoh M,
#>   Suzuki H, Kasukawa T, Hon CC, de Hoon MJ, Shin JW, Carninci P, Jaffe
#>   AE, Leek JT, Favorov A, Franco GR, Langmead B, Marchionni L (2020).
#>   "Recounting the FANTOM CAGE–Associated Transcriptome." _Genome
#>   Research_. doi:10.1101/gr.254656.119
#>   <https://doi.org/10.1101/gr.254656.119>,
#>   <https://doi.org/10.1101/gr.254656.119>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {Recounting the FANTOM CAGE–Associated Transcriptome},
#>     author = {Eddie-Luidy Imada and Diego Fernando Sanchez and Leonardo Collado-Torres and Christopher Wilks and Tejasvi Matam and Wikum Dinalankara and Aleksey Stupnikov and Francisco Lobo-Pereira and Chi-Wai Yip and Kayoko Yasuzawa and Naoto Kondo and Masayoshi Itoh and Harukazu Suzuki and Takeya Kasukawa and Chung Chau Hon and Michiel JL {de Hoon} and Jay W Shin and Piero Carninci and Andrew E. Jaffe and Jeffrey T. Leek and Alexander Favorov and Glória R Franco and Ben Langmead and Luigi Marchionni},
#>     year = {2020},
#>     journal = {Genome Research},
#>     doi = {10.1101/gr.254656.119},
#>     url = {https://doi.org/10.1101/gr.254656.119},
#>   }
```

Please note that the `recount` was only made possible thanks to many
other R and bioinformatics software authors, which are cited either in
the vignettes and/or the paper(s) describing this package.

## Code of Conduct

Please note that the recount project is released with a [Contributor
Code of Conduct](https://bioconductor.org/about/code-of-conduct/). By
contributing to this project, you agree to abide by its terms.

## Development tools

- Continuous code testing is possible thanks to [GitHub
  actions](https://www.tidyverse.org/blog/2020/04/usethis-1-6-0/)
  through *[usethis](https://CRAN.R-project.org/package=usethis)*,
  *[remotes](https://CRAN.R-project.org/package=remotes)*,
  *[sysreqs](https://github.com/r-hub/sysreqs)* and
  *[rcmdcheck](https://CRAN.R-project.org/package=rcmdcheck)* customized
  to use [Bioconductor’s docker
  containers](https://www.bioconductor.org/help/docker/) and
  *[BiocCheck](https://bioconductor.org/packages/3.17/BiocCheck)*.
- Code coverage assessment is possible thanks to
  [codecov](https://codecov.io/gh) and
  *[covr](https://CRAN.R-project.org/package=covr)*.
- The [documentation website](http://leekgroup.github.io/recount) is
  automatically updated thanks to
  *[pkgdown](https://CRAN.R-project.org/package=pkgdown)*.
- The code is styled automatically thanks to
  *[styler](https://CRAN.R-project.org/package=styler)*.
- The documentation is formatted thanks to
  *[devtools](https://CRAN.R-project.org/package=devtools)* and
  *[roxygen2](https://CRAN.R-project.org/package=roxygen2)*.

For more details, check the `dev` directory.

This package was developed using
*[biocthis](https://bioconductor.org/packages/3.17/biocthis)*.

## Teams involved

- [Jeff Leek’s lab at JHBSPH Biostatistics
  Department](http://jtleek.com/),
- [Ben Langmead’s lab at JHU Computer
  Science](https://www.langmead-lab.org/),
- [Kasper Daniel Hansen’s lab at JHBSPH Biostatistics
  Department](https://www.hansenlab.org/),
- [Leonardo Collado-Torres](http://lcolladotor.github.io/) and
  [Andrew E. Jaffe](http://aejaffe.com/) from
  [LIBD](https://www.libd.org/),
- [Abhinav Nellore](https://github.com/nellore),
- Data hosted by [SciServer at JHU](https://www.sciserver.org/).

|  |  |  |
|----|----|----|
| <a href="https://www.langmead-lab.org/"><img src="https://raw.githubusercontent.com/LieberInstitute/recount3-docs/master/logos/hopkins.png" width="250px"></a> | <a href="https://www.libd.org/"><img src="http://lcolladotor.github.io/img/LIBD_logo.jpg" width="250px"></a> | <a href="https://www.sciserver.org/"><img src="https://skyserver.sdss.org/dr14/en/images/sciserver_logo_inverted_vertical.png" width="250px"></a> |

## Where our visitors come from

The number of visitors to the `recount2` websites (this website and the [recount2 website](https://jhubiostatistics.shinyapps.io/recount/)) by country, from Google Analytics. You can also open the [full report](https://datastudio.google.com/reporting/20a077bb-0e3d-4e26-81ac-6c8a2883de38).

<div class="ga-map" data-external="1" data-src="https://datastudio.google.com/embed/reporting/20a077bb-0e3d-4e26-81ac-6c8a2883de38/page/fMUFG" data-title="Visitors to the recount2 websites by country" data-canvas="1000x450" data-parts="map:21,32,563,398;table:584,32,400,398"></div>
<script>
/* Show a Data Studio map report so it can be read on any screen.
   Each <div class="ga-map"> names the report (data-src), its canvas size in
   pixels (data-canvas="1000x450") and where its parts sit on that canvas
   (data-parts="map:x,y,w,h;table:x,y,w,h"). Wide screens show the whole
   report. Narrow screens show the report at full size, cropped into its parts
   stacked one above the other, each scaled to the screen width. If the report
   layout changes in Data Studio, update data-canvas and data-parts. */
(function () {
  if (window.gaMapInit) return;
  window.gaMapInit = true;
  var NARROW = 760;
  var SANDBOX = "allow-storage-access-by-user-activation allow-scripts allow-same-origin allow-popups allow-popups-to-escape-sandbox";
  function nums(s) { return s.split(/[x,]/).map(Number); }
  function frame(el, title) {
    var f = document.createElement("iframe");
    f.src = el.getAttribute("data-src");
    f.title = title;
    f.loading = "lazy";
    f.setAttribute("frameborder", "0");
    f.setAttribute("allowfullscreen", "");
    f.setAttribute("sandbox", SANDBOX);
    f.style.border = "0";
    return f;
  }
  function fit(el) {
    var fs = el.querySelectorAll("iframe[data-w]");
    for (var i = 0; i < fs.length; i++) {
      var f = fs[i], s = f.parentNode.clientWidth / Number(f.getAttribute("data-w"));
      f.style.transform = "scale(" + s + ") translate(" + -f.getAttribute("data-x") + "px, " + -f.getAttribute("data-y") + "px)";
    }
  }
  function draw(el) {
    var width = el.clientWidth;
    if (!width) return;
    var mode = width < NARROW ? "narrow" : "wide";
    var canvas = nums(el.getAttribute("data-canvas"));
    var title = el.getAttribute("data-title") || "Visitors by country";
    if (el.getAttribute("data-mode") !== mode) {
      el.setAttribute("data-mode", mode);
      el.textContent = "";
      if (mode === "wide") {
        var f = frame(el, title);
        f.style.display = "block";
        f.style.width = "100%";
        f.style.aspectRatio = canvas[0] + " / " + canvas[1];
        el.appendChild(f);
      } else {
        var parts = el.getAttribute("data-parts").split(";");
        for (var i = 0; i < parts.length; i++) {
          var name = parts[i].split(":")[0], p = nums(parts[i].split(":")[1]);
          var box = document.createElement("div");
          box.style.cssText = "position:relative;width:100%;overflow:hidden;aspect-ratio:" + p[2] + " / " + p[3] + (i ? ";margin-top:1.25rem" : "");
          var g = frame(el, title + " (" + name + ")");
          g.style.cssText += ";position:absolute;top:0;left:0;transform-origin:0 0;width:" + canvas[0] + "px;height:" + canvas[1] + "px";
          g.setAttribute("data-x", p[0]);
          g.setAttribute("data-y", p[1]);
          g.setAttribute("data-w", p[2]);
          box.appendChild(g);
          el.appendChild(box);
        }
      }
    }
    if (mode === "narrow") fit(el);
  }
  function init() {
    var els = document.querySelectorAll(".ga-map[data-src]");
    for (var i = 0; i < els.length; i++) {
      (function (el) {
        draw(el);
        if (window.ResizeObserver) new ResizeObserver(function () { draw(el); }).observe(el);
      })(els[i]);
    }
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
})();
</script>
