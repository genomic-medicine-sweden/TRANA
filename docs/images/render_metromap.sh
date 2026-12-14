#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

nf-metro validate --with-layout --strict trana_metromap.mmd
nf-metro render trana_metromap.mmd

perl -0pi -e '
    my $css = join "", map {
        my ($id, $fill, $stroke) = @$_;
        ".nf-metro-section-box[data-section-id=\"$id\"] { fill: $fill; stroke: $stroke; }\n"
    } (
        ["preprocessing", "#FFF5CC", "#F0DC8C"],
        ["profiling",     "#E2F4E6", "#B8E0C1"],
        ["reporting",     "#E1EDFA", "#B3CFEE"],
    );
    s{</style>}{$css</style>};
' trana_metromap.svg
