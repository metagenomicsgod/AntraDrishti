# Draws windows\antradrishti.ico from the Studio logo (studio/static/index.html: circle, eye, gut
# curve, focus dot; colours from antradrishti.css) on the masthead's navy-to-teal background.
# The .ico holds PNG frames at 256, 64, 48, 32 and 16 px.
Add-Type -AssemblyName System.Drawing
$out = Join-Path $PSScriptRoot "antradrishti.ico"

function New-LogoPng([int]$size) {
    $bmp = New-Object System.Drawing.Bitmap $size, $size
    $g = [System.Drawing.Graphics]::FromImage($bmp)
    $g.SmoothingMode = [System.Drawing.Drawing2D.SmoothingMode]::AntiAlias
    $g.Clear([System.Drawing.Color]::Transparent)
    $s = $size / 48.0
    # Rounded-square tile with the masthead gradient.
    $r = 10 * $s; $w = $size - 1
    $tile = New-Object System.Drawing.Drawing2D.GraphicsPath
    $tile.AddArc(0, 0, 2*$r, 2*$r, 180, 90); $tile.AddArc($w-2*$r, 0, 2*$r, 2*$r, 270, 90)
    $tile.AddArc($w-2*$r, $w-2*$r, 2*$r, 2*$r, 0, 90); $tile.AddArc(0, $w-2*$r, 2*$r, 2*$r, 90, 90); $tile.CloseFigure()
    $grad = New-Object System.Drawing.Drawing2D.LinearGradientBrush (New-Object System.Drawing.PointF 0,0), (New-Object System.Drawing.PointF $size,$size), ([System.Drawing.ColorTranslator]::FromHtml("#191e47")), ([System.Drawing.ColorTranslator]::FromHtml("#146b67"))
    $g.FillPath($grad, $tile)
    $line = [Math]::Max(1.0, 1.6 * $s)
    # Outer circle.
    $pen = New-Object System.Drawing.Pen ([System.Drawing.Color]::FromArgb(90, 255, 255, 255)), $line
    $g.DrawEllipse($pen, 3*$s, 3*$s, 42*$s, 42*$s)
    # Eye: two arcs from (8,24) to (40,24).
    $eye = New-Object System.Drawing.Drawing2D.GraphicsPath
    $eye.AddBezier(8*$s,24*$s, 12.6*$s,17*$s, 17.9*$s,13.5*$s, 24*$s,13.5*$s)
    $eye.AddBezier(24*$s,13.5*$s, 30.1*$s,13.5*$s, 35.4*$s,17*$s, 40*$s,24*$s)
    $eye.AddBezier(40*$s,24*$s, 35.4*$s,31*$s, 30.1*$s,34.5*$s, 24*$s,34.5*$s)
    $eye.AddBezier(24*$s,34.5*$s, 17.9*$s,34.5*$s, 12.6*$s,31*$s, 8*$s,24*$s)
    $eye.CloseFigure()
    $eyePen = New-Object System.Drawing.Pen ([System.Drawing.ColorTranslator]::FromHtml("#71d3c7")), ([Math]::Max(1.0, 1.8*$s))
    $g.DrawPath($eyePen, $eye)
    # Gut curve (S shape), amber.
    $gut = New-Object System.Drawing.Drawing2D.GraphicsPath
    $gut.AddBezier(18.5*$s,20.2*$s, 18.5*$s,16.6*$s, 29.5*$s,16.6*$s, 29.5*$s,20.2*$s)
    $gut.AddBezier(29.5*$s,20.2*$s, 29.5*$s,23.6*$s, 20.7*$s,22.4*$s, 20.7*$s,26*$s)
    $gut.AddBezier(20.7*$s,26*$s, 20.7*$s,29.4*$s, 29.5*$s,27.9*$s, 29.5*$s,31.4*$s)
    $gutPen = New-Object System.Drawing.Pen ([System.Drawing.ColorTranslator]::FromHtml("#f3b759")), ([Math]::Max(1.2, 2.6*$s))
    $gutPen.StartCap = [System.Drawing.Drawing2D.LineCap]::Round; $gutPen.EndCap = [System.Drawing.Drawing2D.LineCap]::Round
    $g.DrawPath($gutPen, $gut)
    $g.FillEllipse((New-Object System.Drawing.SolidBrush ([System.Drawing.ColorTranslator]::FromHtml("#f3b759"))), (24-2.4)*$s, (24-2.4)*$s, 4.8*$s, 4.8*$s)
    $g.Dispose()
    $ms = New-Object System.IO.MemoryStream
    $bmp.Save($ms, [System.Drawing.Imaging.ImageFormat]::Png); $bmp.Dispose()
    return ,$ms.ToArray()
}

$sizes = 256, 64, 48, 32, 16
$frames = @($sizes | ForEach-Object { ,(New-LogoPng $_) })
$fs = [System.IO.File]::Create($out); $bw = New-Object System.IO.BinaryWriter $fs
$bw.Write([UInt16]0); $bw.Write([UInt16]1); $bw.Write([UInt16]$sizes.Count)
$offset = 6 + 16 * $sizes.Count
for ($i = 0; $i -lt $sizes.Count; $i++) {
    $dim = if ($sizes[$i] -ge 256) { 0 } else { $sizes[$i] }
    $bw.Write([byte]$dim); $bw.Write([byte]$dim); $bw.Write([byte]0); $bw.Write([byte]0)
    $bw.Write([UInt16]1); $bw.Write([UInt16]32); $bw.Write([UInt32]$frames[$i].Length); $bw.Write([UInt32]$offset)
    $offset += $frames[$i].Length
}
foreach ($f in $frames) { $bw.Write($f) }
$bw.Close()
Write-Host "Wrote $out"
# The same logo as Studio's page icon (taskbar icon of the Studio app window).
$static = Join-Path (Split-Path $PSScriptRoot) "studio\static"
Copy-Item -LiteralPath $out -Destination (Join-Path $static "favicon.ico") -Force
[System.IO.File]::WriteAllBytes((Join-Path $static "icon-256.png"), $frames[0])
Write-Host "Wrote studio\static\favicon.ico and icon-256.png"
