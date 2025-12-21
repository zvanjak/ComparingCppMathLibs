# Run Demo Applications
# Usage: .\run_demo.ps1 [library]
# Examples:
#   .\run_demo.ps1           # Run all demos
#   .\run_demo.ps1 mml       # Run only MML demo
#   .\run_demo.ps1 eigen     # Run only Eigen demo

param(
    [string]$Library
)

$demos = @{
    "armadillo" = "app_armadillo\Release\Armadillo_DemoApp.exe"
    "blaze"     = "app_blaze\Release\Blaze_DemoApp.exe"
    "boost"     = "app_boost\Release\Boost_DemoApp.exe"
    "eigen"     = "app_eigen\Release\Eigen_DemoApp.exe"
    "gsl"       = "app_gsl\Release\GSL_DemoApp.exe"
    "mfem"      = "app_mfem\Release\MFEM_DemoApp.exe"
    "mkl"       = "app_mkl\Release\MKL_DemoApp.exe"
    "mml"       = "app_mml\Release\MML_DemoApp.exe"
}

$buildDir = "$PSScriptRoot\build\src"

function Run-Demo($name, $path) {
    $exe = "$buildDir\$path"
    if (Test-Path $exe) {
        Write-Host "`n========== $($name.ToUpper()) Demo ==========" -ForegroundColor Cyan
        & $exe
    } else {
        Write-Host "Error: $exe not found. Did you build in Release mode?" -ForegroundColor Red
    }
}

if ($Library) {
    $key = $Library.ToLower()
    if ($demos.ContainsKey($key)) {
        Run-Demo $key $demos[$key]
    } else {
        Write-Host "Unknown library: $Library" -ForegroundColor Red
        Write-Host "Available: $($demos.Keys -join ', ')"
    }
} else {
    Write-Host "Running all demo applications..." -ForegroundColor Green
    foreach ($demo in $demos.GetEnumerator() | Sort-Object Key) {
        Run-Demo $demo.Key $demo.Value
    }
}
