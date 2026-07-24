param(
    [Parameter(ValueFromRemainingArguments = $true)]
    [string[]] $ComputeArgs
)

$ProjectLinux = "/mnt/c/Users/liuSu/Desktop/development/pgl-quotient-homology"
$Sage = "/home/kaelvio/miniconda3/envs/sage/bin/sage"

& wsl.exe -d Ubuntu -- env `
    DOT_SAGE=/tmp/pgl-quotient-homology/sage `
    SAGE_STARTUP_FILE=/dev/null `
    IPYTHONDIR=/tmp/pgl-quotient-homology/ipython `
    MPLCONFIGDIR=/tmp/pgl-quotient-homology/matplotlib `
    XDG_CACHE_HOME=/tmp/pgl-quotient-homology/cache `
    PYTHONDONTWRITEBYTECODE=1 `
    $Sage -python "$ProjectLinux/scripts/compute.py" @ComputeArgs

exit $LASTEXITCODE
