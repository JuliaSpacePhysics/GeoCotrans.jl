# GeoCotrans.jl

[![DOI](https://zenodo.org/badge/1004669370.svg)](https://doi.org/10.5281/zenodo.15709873)
[![version](https://juliahub.com/docs/General/GeoCotrans/stable/version.svg)](https://juliahub.com/ui/Packages/General/GeoCotrans)

```@docs
GeoCotrans
```

## Installation

```julia
using Pkg
Pkg.add("GeoCotrans")
```

## API Reference

```@autodocs
Modules = [GeoCotrans]
Private = false
Filter = t -> !(t isa Function && occursin(r"^(gei|geo|gsm|gse|mag|sm|j2000)2(gei|geo|gsm|gse|mag|sm|j2000)$", string(nameof(t))))
```

### Frame Shortcuts

```@autodocs
Modules = [GeoCotrans]
Private = false
Filter = t -> t isa Function && occursin(r"^(gei|geo|gsm|gse|mag|sm|j2000)2(gei|geo|gsm|gse|mag|sm|j2000)$", string(nameof(t)))
```
