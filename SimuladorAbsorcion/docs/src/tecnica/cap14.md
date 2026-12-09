# 14. Resumen de ecuaciones clave

![Figura](../assets/diagramas/cadena_modelo.svg)

*Figura 14.1. Cadena del modelo, del aire a la absorción por banda, con el capítulo de cada pieza. El FEM no forma parte de la cadena: resuelve el mismo plenum por otra vía para comprobar el ajuste.*

| **Pieza** | **Ecuación** |
|:--- |:--- |
| Fluido equivalente | ``k_c=\omega\sqrt{\rho_{\mathrm{eq}}/K_{\mathrm{eq}}}``, ``Z_c=\sqrt{\rho_{\mathrm{eq}}K_{\mathrm{eq}}}``, ecs. (4.1)–(4.3) |
| Película | serie ``R_f+\ii\omega m_s``; paralelo ``R_f\,\vert \,\ii\omega m_s``, ecs. (5.1)–(5.2) |
| Cara por áreas | ``1/Z_f=\tau/Z_r+(1-\tau)/(\ii\omega m)``, ec. (5.13) |
| Losa de Biot (columnas) | sistema ``4\times4``, ec. (6.1); ``\alpha=1-\vert R\vert ^2``, ec. (6.4) |
| Mezcla de columnas | ``\alpha=\sum_jw_j\alpha(d_j)``, ec. (6.12) |
| Admitancia en un tramo | ``R_t=ER_bE``, ``Y_t=Y_c(I-R_t)(I+R_t)^{-1}``, ec. (7.3) |
| Capa exacta | ABCD por armónico, ec. (7.11) |
| Absorción en Floquet | ``\alpha=1-\sum\RE(k_{ym})\vert R_m\vert ^2/\RE(k_{y0})``, ec. (7.9) |
| Promedios | Paris (2.2), ponderado (2.3) |
| Residuo | Sabine, Eyring, Fitzroy–Kuttruff (cap. [8](@ref cap-cap-residuo)) |
| Pérdida | sección [9.4](@ref cap-sec-loss) |
