# gui/calculo.jl: página "Comparar resultados" (el cálculo está en src/absorcion_imgui.jl).

const COMP_SEL = Base.RefValue{Bool}[]

# Una casilla por cálculo de la sesión; los nuevos salen marcados
function sincronizar_sel!()
    while length(COMP_SEL) < length(HISTORIA); push!(COMP_SEL, Ref(true)); end
    while length(COMP_SEL) > length(HISTORIA); pop!(COMP_SEL); end
end
const OCT_COMP = [125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0]

function muestra_color(col; tam = 12f0)
    dl = CImGui.GetWindowDrawList()
    p  = CImGui.GetCursorScreenPos()
    y  = p.y + (CImGui.GetFrameHeight() - tam) / 2
    CImGui.AddRectFilled(dl, ImVec2(p.x, y), ImVec2(p.x + tam, y + tam),
                         CImGui.ColorConvertFloat4ToU32(col), 3f0)
    CImGui.Dummy(ImVec2(tam, CImGui.GetFrameHeight()))
end

function pagina_comp()
    cabecera_pagina("Comparar resultados",
        "Superpone cálculos guardados para ver cómo cambia α al variar un parámetro. Los cálculos se " *
        "guardan desde «Modelo de absorción»; aquí también puedes añadir los que ya estén en disco.";
        lee = "Resultados/Calculos/*.json")

    sincronizar_sel!()

    ancho_izq = clamp(CImGui.GetContentRegionAvail().x * 0.36f0, 400f0, 560f0)
    CImGui.BeginChild("comp_izq", ImVec2(ancho_izq, 0f0))

    tarjeta("comp_disco", "Añadir desde disco") do
        combo!("##comp_arch", isempty(ARCHIVOS_CALC) ? ["(no hay cálculos guardados)"] : ARCHIVOS_CALC,
               COMP_ARCH_SEL; w = -FLT_MIN)
        CImGui.BeginDisabled(isempty(ARCHIVOS_CALC))
        btn(ic(:mas) * "Añadir"; w = 120) && seguro(() -> cargar_en_sesion!(ARCHIVOS_CALC[COMP_ARCH_SEL[]]))
        CImGui.SameLine()
        btn("Añadir todos"; w = 130) && seguro(() -> foreach(cargar_en_sesion!, copy(ARCHIVOS_CALC)))
        CImGui.EndDisabled()
        CImGui.SameLine()
        btn(ic(:refrescar) * "Releer"; w = -FLT_MIN) && refrescar_calculos!()
        pista("Vuelve a leer la carpeta Resultados/Calculos")
    end
    CImGui.Spacing()
    sincronizar_sel!()          # "Añadir" puede haber cargado cálculos en este mismo fotograma

    borrar = 0
    tarjeta("comp_sesion", "Cálculos en la sesión ($(length(HISTORIA)))") do
        if isempty(HISTORIA)
            texto_gris("Todavía no hay ninguno.")
        else
            tabla("comp_lista", [("", 28), ("", 18), ("Nombre", -3), ("α 250–2k", 80), ("", 30)]) do
                for (i, (n, r)) in enumerate(HISTORIA)
                    CImGui.PushID(i)
                    fila!(); col!(); CImGui.Checkbox("##sel", COMP_SEL[i])
                    col!(); muestra_color(color_serie(i))
                    col!(); CImGui.AlignTextToFramePadding(); texto(n)
                    hasproperty(r, :title) && pista(string(r.title))
                    col!(); CImGui.AlignTextToFramePadding()
                    texto(@sprintf("%.2f", sum(alfa_en(r, f) for f in (250.0, 500.0, 1000.0, 2000.0)) / 4))
                    col!(); btn(ICONOS_OK[] ? string(ICONOS[:borrar]) : "x"; w = 26) && (borrar = i)
                    pista("Quitar de la sesión (no borra el archivo)")
                    CImGui.PopID()
                end
            end
            CImGui.Spacing()
            btn("Todos"; w = 80) && foreach(s -> s[] = true, COMP_SEL);  CImGui.SameLine()
            btn("Ninguno"; w = 90) && foreach(s -> s[] = false, COMP_SEL); CImGui.SameLine()
            if btn(ic(:borrar) * "Vaciar sesión"; w = -FLT_MIN)
                empty!(HISTORIA); empty!(COMP_SEL)
                log!("Sesión vaciada (los JSON del disco no se borran).")
            end
        end
    end
    if borrar > 0
        deleteat!(HISTORIA, borrar); deleteat!(COMP_SEL, borrar)
    end
    CImGui.EndChild()

    CImGui.SameLine(0f0, 16f0)
    CImGui.BeginChild("comp_der", ImVec2(0f0, 0f0))
    idx = [i for i in eachindex(HISTORIA) if i <= length(COMP_SEL) && COMP_SEL[i][]]
    if isempty(idx)
        tarjeta("comp_vacio") do
            texto_gris(isempty(HISTORIA) ?
                "Guarda cálculos en «Modelo de absorción» o añádelos desde disco para compararlos." :
                "Marca al menos un cálculo de la lista.")
        end
    else
        sel  = [HISTORIA[i] for i in idx]
        cols = [color_serie(i) for i in idx]
        alto_tabla = min(46f0 + 30f0 * length(sel), 260f0)
        plot_alfas("comp_plot", sel; titulo_plot = "Comparación por tercios de octava", colores = cols,
                   tam = ImVec2(-1f0, CImGui.GetContentRegionAvail().y - alto_tabla - 50f0))
        seccion("Valores por banda de octava")
        tabla("comp_oct", vcat([("", 18), ("Cálculo", -3)], [(banda_corta(f), 62) for f in OCT_COMP]);
              alto = alto_tabla) do
            for (k, (n, r)) in enumerate(sel)
                fila!(); col!(); muestra_color(cols[k])
                col!(); CImGui.AlignTextToFramePadding(); texto(n)
                for f in OCT_COMP
                    col!(); CImGui.AlignTextToFramePadding(); texto(@sprintf("%.2f", alfa_en(r, f)))
                end
            end
        end
        btn(ic(:grafico) * "Abrir en GLMakie (exportable)"; w = 280) &&
            seguro(() -> grafico_externo(:plot_compare, sel))
    end
    CImGui.EndChild()
end
