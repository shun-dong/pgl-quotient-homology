param(
    [switch] $Slow
)

$ProjectLinux = "/mnt/c/Users/liuSu/Desktop/development/pgl-quotient-homology"
$Sage = "/home/kaelvio/miniconda3/envs/sage/bin/sage"
$SlowValue = if ($Slow) { "1" } else { "0" }

& wsl.exe -d Ubuntu -- env `
    DOT_SAGE=/tmp/pgl-quotient-homology/sage `
    SAGE_STARTUP_FILE=/dev/null `
    IPYTHONDIR=/tmp/pgl-quotient-homology/ipython `
    MPLCONFIGDIR=/tmp/pgl-quotient-homology/matplotlib `
    XDG_CACHE_HOME=/tmp/pgl-quotient-homology/cache `
    PYTHONDONTWRITEBYTECODE=1 `
    RUN_SLOW=$SlowValue `
    $Sage -python "$ProjectLinux/tests/test_small.py"

exit $LASTEXITCODE
