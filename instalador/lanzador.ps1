# Este script se realizó mediante uso de IA generativa
# lanzador.ps1: arranca el simulador o, si falta Julia o algún paquete, abre el asistente de instalación.
# Instala Julia portable (versión de cada Manifest.toml) en %LOCALAPPDATA%\SimuladorAbsorcion, sin administrador ni PATH,
# y prepara los entornos de la app, del análisis de imagen y del FEM con preparar.jl.
# Estado: %LOCALAPPDATA%\SimuladorAbsorcion\estado.json (si cambia un Manifest, se reinstala ese entorno).
# Con -Configurar abre siempre el asistente. Guardar en UTF-8 con BOM (PowerShell 5.1).
param([switch]$Configurar)

$ErrorActionPreference = 'Stop'
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$Raiz    = Split-Path -Parent $PSScriptRoot
$App     = Join-Path $Raiz 'SimuladorAbsorcion'
$Base    = Join-Path $env:LOCALAPPDATA 'SimuladorAbsorcion'
$EstadoF = Join-Path $Base 'estado.json'
$LogF    = Join-Path $Base 'instalacion.log'
$Prep    = Join-Path $PSScriptRoot 'preparar.jl'

# Funciones compartidas con el hilo de trabajo del asistente (se cargan en los dos).
$Comun = {
    # SHA-256 de los zip oficiales (versions.json de julialang); otras versiones se consultan en línea.
    $ShaConocidos = @{
        '1.11.9'  = '1ae5f16cb10cf23089e002626304c467a8d14ba750a7e02dff32df7cdec85074'
        '1.10.12' = '88177b1089a01f5254454ecbda888542d6038aba4d017a4bf8bc860322d7f9de'
    }

    function Version-Menor([string]$v) { ($v -split '\.')[0..1] -join '.' }

    # julia.exe de la misma versión menor: primero la portable instalada por este asistente,
    # después juliaup y el instalador oficial de julialang.
    function Buscar-Julia([string]$version) {
        $menor = Version-Menor $version
        $cands = @(Join-Path $Base "julia-$version\bin\julia.exe")
        $sitios = @(
            @($Base, "julia-$menor.*"),
            @((Join-Path $HOME '.julia\juliaup'), "julia-$menor.*"),
            @((Join-Path $env:LOCALAPPDATA 'Programs'), "Julia-$menor.*")
        )
        foreach ($s in $sitios) {
            if (Test-Path -LiteralPath $s[0]) {
                Get-ChildItem -LiteralPath $s[0] -Directory -Filter $s[1] -ErrorAction SilentlyContinue |
                    Sort-Object Name -Descending |
                    ForEach-Object { $cands += Join-Path $_.FullName 'bin\julia.exe' }
            }
        }
        foreach ($c in $cands) { if (Test-Path -LiteralPath $c) { return $c } }
        return $null
    }

    function Huella-Entorno([string]$dir) {
        (@('Project.toml', 'Manifest.toml') | ForEach-Object {
            (Get-FileHash -LiteralPath (Join-Path $dir $_) -Algorithm SHA256).Hash
        }) -join '-'
    }

    function Leer-Estado {
        $h = @{}
        if (Test-Path -LiteralPath $EstadoF) {
            try {
                $o = Get-Content -LiteralPath $EstadoF -Raw | ConvertFrom-Json
                foreach ($p in $o.psobject.Properties) { $h[$p.Name] = $p.Value }
            } catch {}
        }
        return $h
    }

    function Guardar-Estado($h) {
        New-Item -ItemType Directory -Force -Path $Base | Out-Null
        $h | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath $EstadoF -Encoding UTF8
    }
}
. $Comun

function Leer-VersionJulia([string]$dir) {
    $m = Join-Path $dir 'Manifest.toml'
    $l = Select-String -LiteralPath $m -Pattern '^julia_version\s*=\s*"([^"]+)"' | Select-Object -First 1
    if (-not $l) { throw "No encuentro julia_version en $m" }
    return $l.Matches[0].Groups[1].Value
}

function Entorno-Listo($e, $estado) {
    $j = Buscar-Julia $e.Version
    $r = $estado[$e.Id]
    if (-not $j -or -not $r) { return $false }
    return ($r.julia -eq $j -and $r.huella -eq (Huella-Entorno $e.Dir))
}

function Iniciar-App {
    $jApp = Buscar-Julia $EApp.Version
    if (-not $jApp) { throw "No encuentro Julia $($EApp.Version)." }
    $jFem = Buscar-Julia $EFem.Version
    if ($jFem) { $env:FEM_JULIA_EXE = $jFem }   # lo lee Ajuste._fem_julia()
    # Misma línea de comandos que SimuladorAbsorcion/lanzar_gui.bat; la consola se queda
    # abierta con el error si Julia termina mal.
    $cmd = 'title Simulador de absorcion - no cierres esta ventana & ' +
           'echo Cargando el simulador, puede tardar un minuto... & ' +
           '"' + $jApp + '" -t auto,1 --gcthreads=1 --project main_gui.jl || pause'
    Start-Process -FilePath $env:ComSpec -ArgumentList ('/s /c "' + $cmd + '"') -WorkingDirectory $App
}

# Trabajo de instalación (se ejecuta en otro runspace para no congelar la ventana).
# Se comunica con la ventana solo a través de la tabla sincronizada $S.
$Trabajo = {
    function Log([string]$m) {
        $S.Cola.Enqueue($m)
        try { [IO.File]::AppendAllText($S.LogFile, $m + "`r`n") } catch {}
    }
    function Fijar([string]$id, [string]$txt, [string]$tipo = 'curso') {
        $S.Estados[$id] = @($txt, $tipo)
    }
    function Paso([string]$txt, [int]$progreso) {
        $S.Paso = $txt; $S.PasoInicio = Get-Date; $S.Progreso = $progreso
        Log ''; Log "=== $txt ==="
    }

    function Descargar([string]$url, [string]$dest, [string]$id) {
        $req = [Net.HttpWebRequest]::Create($url)
        $req.UserAgent = 'SimuladorAbsorcion-instalador'
        $resp = $req.GetResponse()
        $total = $resp.ContentLength
        $in = $resp.GetResponseStream()
        $out = [IO.File]::Create($dest)
        try {
            $buf = New-Object byte[] (1MB); $n = 0L; $ult = -1
            while (($r = $in.Read($buf, 0, $buf.Length)) -gt 0) {
                if ($S.Cancelar) { throw 'Instalación cancelada.' }
                $out.Write($buf, 0, $r); $n += $r
                if ($total -gt 0) {
                    $p = [int](100 * $n / $total)
                    if ($p -ne $ult) {
                        $ult = $p; $S.Progreso = $p
                        Fijar $id ('Descargando… {0} % ({1:N0} de {2:N0} MB)' -f $p, ($n / 1MB), ($total / 1MB))
                    }
                }
            }
        } finally { $out.Close(); $in.Close(); $resp.Close() }
    }

    function Instalar-Julia([string]$version, [string]$id) {
        $menor = Version-Menor $version
        $url = "https://julialang-s3.julialang.org/bin/winnt/x64/$menor/julia-$version-win64.zip"
        $sha = $ShaConocidos[$version]
        if (-not $sha) {
            try {
                $vj = Invoke-RestMethod -Uri 'https://julialang-s3.julialang.org/bin/versions.json' -UseBasicParsing
                $f = $vj.$version.files | Where-Object { $_.os -eq 'winnt' -and $_.arch -eq 'x86_64' -and $_.extension -eq 'zip' } | Select-Object -First 1
                if ($f) { $sha = $f.sha256; $url = $f.url }
            } catch { Log "Aviso: no pude leer versions.json ($($_.Exception.Message)); no se comprobará la suma SHA-256." }
        }
        $desc = Join-Path $S.Base 'descargas'
        New-Item -ItemType Directory -Force -Path $desc | Out-Null
        $zip = Join-Path $desc "julia-$version-win64.zip"

        Paso "Descargando Julia $version" 0
        Log $url
        Descargar $url $zip $id
        if ($sha) {
            Fijar $id 'Comprobando la descarga…'
            $h = (Get-FileHash -LiteralPath $zip -Algorithm SHA256).Hash
            if ($h -ne $sha.ToUpper()) { Remove-Item -LiteralPath $zip -Force; throw "La descarga de Julia $version está corrupta (SHA-256 no coincide). Vuelve a intentarlo." }
            Log 'SHA-256 correcto.'
        }

        Paso "Descomprimiendo Julia $version" -1
        Fijar $id 'Descomprimiendo…'
        Add-Type -AssemblyName System.IO.Compression.FileSystem
        $tmp = Join-Path $S.Base "tmp-julia-$version"
        if (Test-Path -LiteralPath $tmp) { Remove-Item -LiteralPath $tmp -Recurse -Force }
        [IO.Compression.ZipFile]::ExtractToDirectory($zip, $tmp)
        $exe = Get-ChildItem -LiteralPath $tmp -Recurse -Filter 'julia.exe' | Where-Object { $_.Directory.Name -eq 'bin' } | Select-Object -First 1
        if (-not $exe) { throw "El zip de Julia $version no contiene bin\julia.exe." }
        $destino = Join-Path $S.Base "julia-$version"
        if (Test-Path -LiteralPath $destino) { Remove-Item -LiteralPath $destino -Recurse -Force }
        Move-Item -LiteralPath $exe.Directory.Parent.FullName -Destination $destino
        Remove-Item -LiteralPath $tmp -Recurse -Force -ErrorAction SilentlyContinue
        Remove-Item -LiteralPath $zip -Force -ErrorAction SilentlyContinue
        Log "Julia $version instalada en $destino"
    }

    function Preparar-Entorno($t, [string]$julia) {
        Paso "$($t.Nombre) (Julia $($t.Version))" -1
        Fijar $t.Id 'Instalando paquetes…'
        $psi = New-Object Diagnostics.ProcessStartInfo
        $psi.FileName = $julia
        $psi.Arguments = '--startup-file=no --project="' + $t.Dir + '" "' + $S.Prep + '"'
        $psi.WorkingDirectory = $t.Dir
        $psi.UseShellExecute = $false
        $psi.CreateNoWindow = $true
        $psi.RedirectStandardOutput = $true
        $psi.RedirectStandardError = $true
        $psi.StandardOutputEncoding = [Text.Encoding]::UTF8
        $psi.StandardErrorEncoding = [Text.Encoding]::UTF8
        $p = [Diagnostics.Process]::Start($psi)
        $S.Proceso = $p
        $err = $p.StandardError.ReadToEndAsync()
        while ($null -ne ($l = $p.StandardOutput.ReadLine())) {
            Log ('   ' + $l)
            if ($l -match 'Precompil') { Fijar $t.Id 'Precompilando… (lo más lento)' }
            elseif ($l -match 'Installed|Downloaded|Downloading') { Fijar $t.Id 'Descargando paquetes…' }
        }
        $p.WaitForExit()
        $S.Proceso = $null
        if ($err.Result) { Log $err.Result }
        if ($S.Cancelar) { throw 'Instalación cancelada.' }
        if ($p.ExitCode -ne 0) { throw "Julia terminó con código $($p.ExitCode) al preparar «$($t.Nombre)». Mira el registro." }

        $est = Leer-Estado
        $est[$t.Id] = @{ julia = $julia; huella = (Huella-Entorno $t.Dir); fecha = (Get-Date -Format s) }
        Guardar-Estado $est
        Fijar $t.Id '✔ Listo' 'ok'
    }

    try {
        Log ("Instalación iniciada " + (Get-Date -Format 'yyyy-MM-dd HH:mm:ss'))
        foreach ($t in $S.Tareas) {
            if ($S.Cancelar) { throw 'Instalación cancelada.' }
            $jid = 'j-' + $t.Version
            $julia = Buscar-Julia $t.Version
            if (-not $julia) {
                Instalar-Julia $t.Version $jid
                $julia = Buscar-Julia $t.Version
                if (-not $julia) { throw "Tras instalar Julia $($t.Version) no encuentro julia.exe." }
            }
            Fijar $jid '✔ Lista' 'ok'
            Preparar-Entorno $t $julia
        }
        $est = Leer-Estado
        $est['omitirFem'] = [bool]$S.OmitirFem
        Guardar-Estado $est
        $S.Paso = 'Todo listo.'; $S.Progreso = 100
        Log ''; Log '=== Todo listo ==='
    } catch {
        $S.Error = $_.Exception.Message
        foreach ($k in @($S.Estados.Keys)) { if ($S.Estados[$k][1] -eq 'curso') { Fijar $k '✖ Error' 'error' } }
        Log ''; Log ('ERROR: ' + $S.Error)
    } finally {
        $S.Terminado = $true
    }
}

function Mostrar-Asistente {
    Add-Type -AssemblyName System.Windows.Forms, System.Drawing
    try {
        Add-Type -Namespace Lanzador -Name Dpi -MemberDefinition '[DllImport("user32.dll")] public static extern bool SetProcessDPIAware();'
        [void][Lanzador.Dpi]::SetProcessDPIAware()
    } catch {}
    [Windows.Forms.Application]::EnableVisualStyles()
    # Coordenadas pensadas a 96 ppp, escaladas a mano (las fuentes ya escalan solas).
    $gfx = [Drawing.Graphics]::FromHwnd([IntPtr]::Zero); $k = $gfx.DpiX / 96.0; $gfx.Dispose()
    function E([double]$v) { [int][math]::Round($v * $k) }
    function Pos($c, $x, $y, $w, $h) { $c.SetBounds((E $x), (E $y), (E $w), (E $h)) }

    $fuente  = New-Object Drawing.Font('Segoe UI', 10)
    $verde   = [Drawing.Color]::FromArgb(30, 130, 60)
    $rojo    = [Drawing.Color]::FromArgb(190, 40, 40)
    $azul    = [Drawing.Color]::FromArgb(30, 90, 170)
    $gris    = [Drawing.Color]::FromArgb(110, 110, 110)

    $f = New-Object Windows.Forms.Form
    $f.Text = 'Simulador de absorción de falso techo — instalación'
    $f.Font = $fuente
    $f.AutoScaleMode = 'None'
    $f.ClientSize = New-Object Drawing.Size((E 820), (E 726))
    $f.MinimumSize = New-Object Drawing.Size((E 720), (E 600))
    $f.StartPosition = 'CenterScreen'
    $f.BackColor = [Drawing.Color]::White

    $titulo = New-Object Windows.Forms.Label
    $titulo.Text = 'Simulador de absorción de falso techo'
    $titulo.Font = New-Object Drawing.Font('Segoe UI Semibold', 15)
    Pos $titulo 20 14 780 34; $titulo.Anchor = 'Top,Left,Right'
    $f.Controls.Add($titulo)

    $intro = New-Object Windows.Forms.Label
    $intro.Text = "El simulador está escrito en Julia. La primera vez este asistente descarga Julia " +
                  "(dos versiones, sin permisos de administrador y sin cambiar nada del sistema) y las " +
                  "librerías que usa, unos 3–4 GB. Según la conexión y el ordenador tarda entre 20 y 45 minutos; " +
                  "las siguientes veces el simulador arranca directamente."
    Pos $intro 20 52 780 70; $intro.Anchor = 'Top,Left,Right'
    $intro.ForeColor = $gris
    $f.Controls.Add($intro)

    $lv = New-Object Windows.Forms.ListView
    $lv.View = 'Details'; $lv.FullRowSelect = $true; $lv.HeaderStyle = 'Nonclickable'
    Pos $lv 20 128 780 150; $lv.Anchor = 'Top,Left,Right'
    [void]$lv.Columns.Add('Componente', (E 330))
    [void]$lv.Columns.Add('Estado', (E 420))
    $f.Controls.Add($lv)

    $chkFem = New-Object Windows.Forms.CheckBox
    $chkFem.Text = 'Incluir la validación FEM (Julia 1.10 + Gridap/Gmsh; opcional, ~1 GB más)'
    Pos $chkFem 20 288 780 26; $chkFem.Anchor = 'Top,Left,Right'
    $f.Controls.Add($chkFem)

    $chkArr = New-Object Windows.Forms.CheckBox
    $chkArr.Text = 'Arrancar el simulador al terminar'
    $chkArr.Checked = $true
    Pos $chkArr 20 314 780 26; $chkArr.Anchor = 'Top,Left,Right'
    $f.Controls.Add($chkArr)

    $estadoLbl = New-Object Windows.Forms.Label
    Pos $estadoLbl 20 346 780 24; $estadoLbl.Anchor = 'Top,Left,Right'
    $estadoLbl.ForeColor = $azul
    $f.Controls.Add($estadoLbl)

    $barra = New-Object Windows.Forms.ProgressBar
    Pos $barra 20 372 780 20; $barra.Anchor = 'Top,Left,Right'
    $f.Controls.Add($barra)

    $log = New-Object Windows.Forms.TextBox
    $log.Multiline = $true; $log.ReadOnly = $true; $log.ScrollBars = 'Both'; $log.WordWrap = $false
    $log.Font = New-Object Drawing.Font('Consolas', 9)
    $log.BackColor = [Drawing.Color]::FromArgb(248, 248, 248)
    Pos $log 20 402 780 262; $log.Anchor = 'Top,Bottom,Left,Right'
    $f.Controls.Add($log)

    $btnInst = New-Object Windows.Forms.Button
    Pos $btnInst 20 676 220 36; $btnInst.Anchor = 'Bottom,Left'
    $f.Controls.Add($btnInst)

    $btnArr = New-Object Windows.Forms.Button
    $btnArr.Text = 'Arrancar el simulador'
    Pos $btnArr 250 676 200 36; $btnArr.Anchor = 'Bottom,Left'
    $f.Controls.Add($btnArr)

    $btnLog = New-Object Windows.Forms.Button
    $btnLog.Text = 'Abrir registro'
    Pos $btnLog 560 676 120 36; $btnLog.Anchor = 'Bottom,Right'
    $f.Controls.Add($btnLog)

    $btnCerrar = New-Object Windows.Forms.Button
    $btnCerrar.Text = 'Cerrar'
    Pos $btnCerrar 690 676 110 36; $btnCerrar.Anchor = 'Bottom,Right'
    $f.Controls.Add($btnCerrar)

    # Filas: una por versión de Julia y una por entorno de paquetes.
    $filas = @{}
    function Fila([string]$id, [string]$texto) {
        $it = New-Object Windows.Forms.ListViewItem($texto)
        [void]$it.SubItems.Add('')
        $it.UseItemStyleForSubItems = $false
        [void]$lv.Items.Add($it)
        $filas[$id] = $it
    }
    function Pintar([string]$id, [string]$texto, [string]$tipo) {
        $sub = $filas[$id].SubItems[1]
        $sub.Text = $texto
        switch ($tipo) { 'ok' { $sub.ForeColor = $verde } 'error' { $sub.ForeColor = $rojo }
                         'curso' { $sub.ForeColor = $azul } default { $sub.ForeColor = $gris } }
    }
    # Una fila por versión de Julia (la 1.11 la comparten el simulador y el análisis de imagen)
    foreach ($e in $Entornos) {
        if (-not $filas.ContainsKey('j-' + $e.Version)) {
            $usos = ($Entornos | Where-Object { $_.Version -eq $e.Version } | ForEach-Object { $_.Uso }) -join ', '
            Fila ('j-' + $e.Version) ("Julia $($e.Version)  ($usos)")
        }
        Fila $e.Id $e.Nombre
    }

    $script:ocupado = $false
    $script:todoListo = $false
    function Refrescar {
        $estado = Leer-Estado
        $listos = 0
        foreach ($e in $Entornos) {
            $j = Buscar-Julia $e.Version
            if ($j) {
                $origen = if ($j.StartsWith($Base)) { 'instalada por el asistente' } elseif ($j -like '*\juliaup\*') { 'juliaup' } else { 'instalador oficial' }
                Pintar ('j-' + $e.Version) ("✔ Lista ($origen)") 'ok'
            } else { Pintar ('j-' + $e.Version) 'Pendiente de descargar' 'pend' }
            if (Entorno-Listo $e $estado) { Pintar $e.Id '✔ Listo' 'ok'; $listos++ }
            elseif ($estado[$e.Id]) { Pintar $e.Id 'Hay que actualizar (cambió el Manifest)' 'pend' }
            else { Pintar $e.Id 'Pendiente de instalar' 'pend' }
        }
        $femListo = Entorno-Listo $EFem $estado
        $chkFem.Checked = $femListo -or -not $estado['omitirFem']
        $appListo = Entorno-Listo $EApp $estado
        $script:todoListo = $appListo -and (Entorno-Listo $EImg $estado) -and ($femListo -or [bool]$estado['omitirFem'])
        $btnArr.Enabled = $appListo
        if ($listos -eq $Entornos.Count) {
            $btnInst.Text = 'Reparar / reinstalar'
            $estadoLbl.Text = 'Todo está instalado.'
        } else {
            $btnInst.Text = 'Instalar'
            $estadoLbl.Text = 'Pulsa «Instalar» para preparar lo que falta.'
        }
        $barra.Style = 'Continuous'; $barra.Value = 0
    }
    Refrescar

    if (Test-Path -LiteralPath $LogF) {
        $log.Text = "(Registro de la instalación anterior: $LogF)`r`n"
    }

    $S = [hashtable]::Synchronized(@{})
    $timer = New-Object Windows.Forms.Timer
    $timer.Interval = 200

    $btnInst.Add_Click({
        $unidad = (Split-Path -Qualifier $Base).TrimEnd(':')
        $libre = (Get-PSDrive -Name $unidad).Free
        if ($libre -lt 6GB) {
            $r = [Windows.Forms.MessageBox]::Show(("Solo quedan {0:N1} GB libres en {1}:. Se recomiendan al menos 6 GB. ¿Continuar igualmente?" -f ($libre / 1GB), $unidad),
                'Poco espacio', 'YesNo', 'Warning')
            if ($r -ne 'Yes') { return }
        }
        $tareas = @($Entornos | Where-Object { $_.Id -ne 'fem' -or $chkFem.Checked })
        $S.Clear()
        $S.Cola = New-Object 'System.Collections.Concurrent.ConcurrentQueue[string]'
        $S.Estados = [hashtable]::Synchronized(@{})
        $S.Tareas = $tareas
        $S.OmitirFem = -not $chkFem.Checked
        $S.Base = $Base; $S.Prep = $Prep; $S.LogFile = $LogF
        $S.Progreso = 0; $S.Paso = 'Empezando…'; $S.PasoInicio = Get-Date
        $S.Cancelar = $false; $S.Terminado = $false; $S.Error = $null; $S.Proceso = $null
        New-Item -ItemType Directory -Force -Path $Base | Out-Null
        Set-Content -LiteralPath $LogF -Value '' -Encoding UTF8
        foreach ($t in $tareas) { Pintar ('j-' + $t.Version) 'En cola' 'pend'; Pintar $t.Id 'En cola' 'pend' }
        if (-not $chkFem.Checked) {
            if (-not ($tareas | Where-Object { $_.Version -eq $EFem.Version })) { Pintar ('j-' + $EFem.Version) 'Omitida' 'pend' }
            Pintar 'fem' 'Omitido' 'pend'
        }
        $log.Clear()

        $rs = [runspacefactory]::CreateRunspace()
        $rs.Open()
        foreach ($n in 'S', 'Base', 'EstadoF') { $rs.SessionStateProxy.SetVariable($n, (Get-Variable $n -ValueOnly)) }
        $ps = [powershell]::Create()
        $ps.Runspace = $rs
        [void]$ps.AddScript($Comun.ToString() + "`n" + $Trabajo.ToString())
        $script:trabajo = @{ PS = $ps; Asinc = $ps.BeginInvoke() }

        $script:ocupado = $true
        $btnInst.Enabled = $false; $btnArr.Enabled = $false; $chkFem.Enabled = $false
        $btnCerrar.Text = 'Cancelar'
        $timer.Start()
    })

    $timer.Add_Tick({
        $sb = New-Object Text.StringBuilder
        $l = $null
        while ($S.Cola.TryDequeue([ref]$l)) { [void]$sb.AppendLine($l) }
        if ($sb.Length -gt 0) {
            if ($log.TextLength -gt 400000) { $log.Text = $log.Text.Substring($log.TextLength - 200000) }
            $log.AppendText($sb.ToString())
        }
        foreach ($k in @($S.Estados.Keys)) { $v = $S.Estados[$k]; Pintar $k $v[0] $v[1] }
        $t = (Get-Date) - $S.PasoInicio
        $estadoLbl.Text = '{0}   ({1:00}:{2:00})' -f $S.Paso, [math]::Floor($t.TotalMinutes), $t.Seconds
        if ($S.Progreso -lt 0) { $barra.Style = 'Marquee' }
        else { $barra.Style = 'Continuous'; $barra.Value = [math]::Min(100, [math]::Max(0, [int]$S.Progreso)) }

        if ($S.Terminado) {
            $timer.Stop()
            try { $script:trabajo.PS.EndInvoke($script:trabajo.Asinc); $script:trabajo.PS.Runspace.Close(); $script:trabajo.PS.Dispose() } catch {}
            $script:ocupado = $false
            $btnInst.Enabled = $true; $chkFem.Enabled = $true; $btnCerrar.Text = 'Cerrar'
            $barra.Style = 'Continuous'
            if ($S.Error) {
                $barra.Value = 0
                $btnArr.Enabled = Entorno-Listo $EApp (Leer-Estado)
                $estadoLbl.Text = 'Error: ' + $S.Error
                $estadoLbl.ForeColor = $rojo
                if (-not $S.Cancelar) {
                    [void][Windows.Forms.MessageBox]::Show(
                        "No se pudo completar la instalación:`n`n$($S.Error)`n`n" +
                        "Comprueba la conexión a Internet y pulsa «Instalar» otra vez: se continúa desde donde se quedó. " +
                        "Si vuelve a fallar, envía el registro ($LogF) a quien te pasó el simulador.",
                        'Error en la instalación', 'OK', 'Error')
                }
            } else {
                $estadoLbl.ForeColor = $verde
                Refrescar
                $estadoLbl.Text = 'Todo listo.'
                if ($chkArr.Checked) { Iniciar-App; $f.Close() }
            }
        }
    })

    $btnArr.Add_Click({ Iniciar-App; $f.Close() })
    $btnLog.Add_Click({ if (Test-Path -LiteralPath $LogF) { Start-Process notepad.exe -ArgumentList ('"' + $LogF + '"') } })
    $btnCerrar.Add_Click({ $f.Close() })

    $f.Add_FormClosing({
        param($sender, $ev)
        if (-not $script:ocupado) { return }
        $r = [Windows.Forms.MessageBox]::Show("La instalación está en marcha. ¿Cancelarla?`n(Se podrá continuar más tarde.)", 'Cancelar', 'YesNo', 'Question')
        if ($r -ne 'Yes') { $ev.Cancel = $true; return }
        $S.Cancelar = $true
        $p = $S.Proceso
        if ($p) { try { & taskkill.exe /T /F /PID $p.Id | Out-Null } catch {} }
    })

    # Solo para pruebas: LANZADOR_AUTOINSTALAR=1 pulsa "Instalar" al abrir.
    if ($env:LANZADOR_AUTOINSTALAR -eq '1') { $f.Add_Shown({ $btnInst.PerformClick() }) }
    [void]$f.ShowDialog()
}

try {
    if ($Raiz -like "$env:TEMP*" -or $Raiz -like '*\AppData\Local\Temp\*') {
        throw "Parece que estás abriendo el simulador desde dentro del .zip.`n`nPrimero descomprímelo (clic derecho en el .zip → «Extraer todo…») y después abre «Iniciar simulador» desde la carpeta descomprimida."
    }
    if (-not (Test-Path -LiteralPath (Join-Path $App 'main_gui.jl'))) {
        throw "No encuentro $App\main_gui.jl. El lanzador tiene que estar en la carpeta «instalador» junto a «SimuladorAbsorcion»."
    }
    $DirImg = Join-Path $App 'src\scripts\Imagenes'
    $DirFem = Join-Path $App 'src\modos'
    $Entornos = @(
        [pscustomobject]@{ Id = 'app'; Nombre = 'Paquetes del simulador'; Uso = 'simulador'
                           Dir = $App; Version = (Leer-VersionJulia $App) }
        [pscustomobject]@{ Id = 'img'; Nombre = 'Paquetes del análisis de imagen'; Uso = 'imagen de la placa'
                           Dir = $DirImg; Version = (Leer-VersionJulia $DirImg) }
        [pscustomobject]@{ Id = 'fem'; Nombre = 'Paquetes de la validación FEM'; Uso = 'validación FEM'
                           Dir = $DirFem; Version = (Leer-VersionJulia $DirFem) }
    )
    $EApp, $EImg, $EFem = $Entornos

    if (-not $Configurar) {
        $estado = Leer-Estado
        $appOk = (Entorno-Listo $EApp $estado) -and (Entorno-Listo $EImg $estado)
        $femOk = (Entorno-Listo $EFem $estado) -or [bool]$estado['omitirFem']
        if ($appOk -and $femOk) { Iniciar-App; exit 0 }
    }
    Mostrar-Asistente
} catch {
    Add-Type -AssemblyName System.Windows.Forms
    [void][Windows.Forms.MessageBox]::Show($_.Exception.Message, 'Simulador de absorción', 'OK', 'Error')
    exit 1
}
