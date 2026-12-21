# Self-contained SVG. All three panels use the same flow series as the CSVs.
function plot_comparison(result, path)
    open(path, "w") do io
        ink, muted, grid = "#192f44", "#4b6477", "#dce6ec"
        paper, model = "#067365", "#b54323"
        label(x,y,s; size=14, color=ink, align="start", weight=400) =
            println(io, """<text x="$x" y="$y" fill="$color" font-size="$size" text-anchor="$align" font-weight="$weight">$s</text>""")
        line(x,y,u,v,c,w=1) = println(io, """<line x1="$x" x2="$u" y1="$y" y2="$v" stroke="$c" stroke-width="$w"/>""")
        dot(x,y,c) = println(io, """<circle cx="$x" cy="$y" r="3.8" fill="$c"/>""")
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="1260" height="565" viewBox="0 0 1260 565" font-family="DejaVu Sans, sans-serif">
        <title>Échangeur gyroïde — comparaison avec Dutkowski et al. (2025)</title>
        <rect width="1260" height="565" fill="white"/>""")
        label(34,44,"Gyroïde eau/eau · cœur de 40 × 40 × 200 mm", size=25, weight=700)
        label(34,75,"Dutkowski et al. (2025) · figures 5 à 7 · relevé manuel", size=16, color=paper)
        label(705,75,"GaSdf · cellule $(result.samples_per_axis)³ · sans recalage", size=16, color=model)
        for (i, title, caption, ymax, ticks) in (
                (1, "Coefficient global à Re imposés", "U en W/(m²·K)", 900, 0:200:800),
                (2, "Puissance par débit froid", "Q en W", 550, 0:100:500),
                (3, "Perte de charge côté froid", "Δp en Pa · échelle logarithmique", 4, -1:4))
            x0 = 80 + (i-1)*413
            x(j) = x0 + (j-0.5)*82
            y(v) = 402 - 236 * (i == 3 ? (log10(v)+1)/5 : v/ymax)
            label(x0-42,121,title, size=18, weight=700)
            label(x0-42,146,caption, color=muted)
            for t in ticks
                v = i == 3 ? 10.0^t : t
                line(x0,y(v),x0+328,y(v),grid)
                label(x0-8,y(v)+5, 0 < v < 1 ? "0,1" : string(Int(v)), align="end", color=muted, size=12)
            end
            for (j,f) in enumerate(result.flows)
                label(x(j),426,replace(string(f.cold_kg_h),"."=>","), align="middle", size=13)
                if i == 1
                    for t in result.thermal
                        t.cold_kg_h == f.cold_kg_h || continue
                        dot(x(j)-8,y(t.U_read_W_m2K),paper)
                        dot(x(j)+8,y(t.U_at_Re_W_m2K),model)
                    end
                elseif i == 2
                    for (dx,lo,hi,c) in ((-8,f.Q_read_min_W,f.Q_read_max_W,paper),
                                         (8,f.Q_at_8_W,f.Q_at_25_W,model))
                        line(x(j)+dx,y(lo),x(j)+dx,y(hi),c,3)
                        dot(x(j)+dx,y(lo),c)
                        dot(x(j)+dx,y(hi),c)
                    end
                else
                    dot(x(j)-8,y(f.dp_read_Pa),paper)
                    dot(x(j)+8,y(f.dp_model_Pa),model)
                end
            end
            label(x0+164,451,"Débit froid (kg/h)", color=muted, align="middle")
        end
        line(34,475,1226,475,grid)
        label(34,502,"U compare 49 couples de Reynolds. Q compare les plages lues aux calculs pour 8 et 25 kg/h côté chaud.")
        label(34,528,"Δp inclut les raccords du banc réel. GaSdf utilise une perte forfaitaire fondée sur la vitesse dans le cœur.", color=muted)
        println(io, "</svg>")
    end
end
