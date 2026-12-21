# Compare the tube profile at sampled radii and show one true voxel slice.
function plot_results(path, t, n, r)
    open(path, "w") do io
        label(x,y,s; size=14, color="#183449", anchor="start") =
            println(io, """<text x="$x" y="$y" fill="$color" font-size="$size" text-anchor="$anchor">$s</text>""")
        rect(x,y,w,h,c) =
            println(io, """<rect x="$x" y="$y" width="$w" height="$h" fill="$c"/>""")
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="552" font-family="DejaVu Sans, sans-serif">
        <title>Écoulement LBM dans un tube et une cellule gyroïde</title>""")
        rect(0,0,1060,552,"white")
        label(34,42,"Écoulement périodique  ·  eau à 20 °C", size=25)
        label(34,86,"Tube de 10 mm  ·  vitesse axiale (µm/s)", size=18)
        label(579,86,"Gyroïde de 20 mm  ·  norme de la vitesse", size=18)
        label(34,112,"Points LBM en bleu et solution de Poiseuille en orange")
        k = n ÷ 2 + 1
        z = (k - (n+1)/2) * r.dx_m * 1000
        label(579,112,@sprintf("Coupe à z = %.3f mm  ·  maille %d³", z, n))
        xaxis(rad) = 80 + rad * 82000
        yaxis(v) = 456 - v * 1.2e6
        for u in 0:50:250
            y = yaxis(u*1e-6)
            rect(80,y,410,1,"#dbe5ed")
            label(69,y+5,u,anchor="end")
        end
        for mm in 0:5
            x = xaxis(mm/1000)
            rect(x,156,1,300,"#dbe5ed")
            label(x,479,mm,anchor="middle")
        end
        label(280,504,"Distance à l’axe (mm)",anchor="middle")
        for (rad,v) in zip(t.radii_m, t.result.velocity_m_s)
            @printf(io, "<circle cx=\"%.2f\" cy=\"%.2f\" r=\"2.5\" fill=\"#16719c\"/>\n", xaxis(rad), yaxis(v[3]))
        end
        points = join(("$(xaxis(a)),$(yaxis(0.04*(0.005^2-a^2)/(4WATER.μ)))" for a in range(0,0.005,length=101)), " ")
        println(io, """<polyline points="$points" fill="none" stroke="#fd822a" stroke-width="2"/>""")
        label(34,534,@sprintf("Erreur sur le débit  %+.3f %%     ·     Erreur de profil  %.3f %%", 100t.flow_error, 100t.profile_error))

        slice = [(p, 1e6*sqrt(sum(abs2,v))) for (p,v) in zip(r.sites, r.velocity_m_s) if p[3] == k]
        top = ceil(maximum(last, slice)/10)*10
        color(s) = @sprintf("#%02x%02x%02x", round(Int,22+220s^2), round(Int,49+181s), round(Int,93+280s*(1-s)-42s))
        h = 340/n
        println(io, """<g shape-rendering="crispEdges">""")
        rect(580,138,340,340,"#edf1f5")
        for (p,speed) in slice
            rect(580+(p[1]-1)*h,138+(n-p[2])*h,h,h,color(speed/top))
        end
        for i in 0:99
            rect(944,138+i*3.4,16,3.4,color(1-i/99))
        end
        println(io, "</g>")
        for f in (0,0.5,1)
            label(970,478-f*340+4,round(Int,top*f))
        end
        label(943,504,"µm/s")
        label(580,534,"Le gris délimite la zone hors du circuit simulé.")
        println(io, "</svg>")
    end
end
