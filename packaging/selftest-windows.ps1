# Start the frozen app the way a user does (windowed exe, no console),
# let it drive itself (RETICORE_STUDIO_SELFTEST) and collect what happened.
$ErrorActionPreference = "Continue"
New-Item -ItemType Directory -Force selftest | Out-Null
$result = Join-Path $PWD "selftest\result.json"
$env:RETICORE_STUDIO_SELFTEST = $result
$log = Join-Path $env:LOCALAPPDATA "ReticoreStudio\reticore-studio.log"
if (Test-Path $log) { Remove-Item $log }

$p = Start-Process "dist\ReticoreStudio\ReticoreStudio.exe" -ArgumentList "--debug" -PassThru
$finished = $p.WaitForExit(120000)
if (-not $finished) {
  Add-Type -AssemblyName System.Windows.Forms, System.Drawing
  $b = [System.Windows.Forms.Screen]::PrimaryScreen.Bounds
  $bmp = New-Object System.Drawing.Bitmap $b.Width, $b.Height
  [System.Drawing.Graphics]::FromImage($bmp).CopyFromScreen($b.Location, [System.Drawing.Point]::Empty, $b.Size)
  $bmp.Save((Join-Path $PWD "selftest\screen.png"))
  Write-Host "App did not finish within 120 s: it hangs. Killing it."
  Stop-Process -Id $p.Id -Force
}
if (Test-Path $log) { Copy-Item $log selftest\ ; Write-Host "----- log -----"; Get-Content $log }
if (Test-Path $result) {
  Write-Host "----- result -----"; Get-Content $result
  $ok = (Get-Content $result | ConvertFrom-Json).ok
} else { $ok = $false; Write-Host "No self-test result was written." }
if (-not $ok) { exit 1 }
