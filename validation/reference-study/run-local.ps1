param(
  [Parameter(Mandatory = $true)][string]$OutputDirectory,
  [int]$Workers = 4,
  [int]$WallMinutes = 120,
  [long]$MemoryBytes = 4294967296,
  [switch]$Pilot
)
$ErrorActionPreference = 'Stop'
if ($Workers -lt 1 -or $Workers -gt 4 -or $WallMinutes -lt 1 -or $WallMinutes -gt 120 -or
    $MemoryBytes -lt 1 -or $MemoryBytes -gt 4294967296) { throw 'Limits exceed the authorized local bounds.' }
$repo = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$workerScript = Join-Path $PSScriptRoot 'run-worker.R'
New-Item -ItemType Directory -Force -Path $OutputDirectory | Out-Null
$root = (Resolve-Path -LiteralPath $OutputDirectory).Path
foreach ($name in 'LANG','LC_ALL','LC_CTYPE') { [Environment]::SetEnvironmentVariable($name, $null, 'Process') }
$env:Path = [Environment]::GetEnvironmentVariable('Path', 'Machine') + ';' + [Environment]::GetEnvironmentVariable('Path', 'User')
$rscript = (Get-Command Rscript.exe -ErrorAction Stop).Source
foreach ($name in 'OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS') {
  [Environment]::SetEnvironmentVariable($name, '1', 'Process')
}

# The Windows job caps aggregate commit and terminates owned children if the supervisor exits.
Add-Type -TypeDefinition @'
using System;
using System.Runtime.InteropServices;
public static class StudyJob {
  [StructLayout(LayoutKind.Sequential)] struct Basic { public long a,b; public uint flags; public UIntPtr min,max; public uint active; public UIntPtr affinity; public uint priority,scheduling; }
  [StructLayout(LayoutKind.Sequential)] struct IO { public ulong a,b,c,d,e,f; }
  [StructLayout(LayoutKind.Sequential)] struct Extended { public Basic basic; public IO io; public UIntPtr processLimit,jobLimit,peakProcess,peakJob; }
  [DllImport("kernel32.dll", CharSet=CharSet.Unicode, SetLastError=true)] static extern IntPtr CreateJobObject(IntPtr a, string b);
  [DllImport("kernel32.dll", SetLastError=true)] static extern bool SetInformationJobObject(IntPtr j, int c, IntPtr v, uint n);
  [DllImport("kernel32.dll", SetLastError=true)] static extern bool AssignProcessToJobObject(IntPtr j, IntPtr p);
  [DllImport("kernel32.dll", SetLastError=true)] public static extern bool CloseHandle(IntPtr h);
  public static IntPtr Create(ulong limit) {
    IntPtr j=CreateJobObject(IntPtr.Zero,null); if(j==IntPtr.Zero) throw new System.ComponentModel.Win32Exception();
    Extended x=new Extended(); x.basic.flags=0x2000 | 0x200; x.jobLimit=new UIntPtr(limit);
    int size=Marshal.SizeOf(typeof(Extended)); IntPtr ptr=Marshal.AllocHGlobal(size);
    try { Marshal.StructureToPtr(x,ptr,false); if(!SetInformationJobObject(j,9,ptr,(uint)size)) throw new System.ComponentModel.Win32Exception(); }
    catch { CloseHandle(j); throw; } finally { Marshal.FreeHGlobal(ptr); }
    return j;
  }
  public static void Assign(IntPtr j, IntPtr p) { if(!AssignProcessToJobObject(j,p)) throw new System.ComponentModel.Win32Exception(); }
}
'@
$job = [StudyJob]::Create([uint64]$MemoryBytes)
$mode = if ($Pilot) { 'pilot' } else { 'full' }
$expectedShards = if ($Pilot) { 64 } else { 4608 }
$runId = (Get-Date -Format 'yyyyMMdd-HHmmss-fff') + '-' + $PID
$children = @()
$watch = [Diagnostics.Stopwatch]::StartNew()
try {
  $mask = [long][Diagnostics.Process]::GetCurrentProcess().ProcessorAffinity
  $cores = @(0..62 | Where-Object { ($mask -band ([long]1 -shl $_)) -ne 0 } | Select-Object -First $Workers)
  if ($cores.Count -lt $Workers) { throw 'Not enough permitted logical processors.' }
  for ($i = 1; $i -le $Workers; $i++) {
    $dir = Join-Path $root ("worker-{0}" -f $i)
    New-Item -ItemType Directory -Force -Path $dir | Out-Null
    $stdout = Join-Path $root ("worker-{0}.{1}.out.log" -f $i, $runId)
    $stderr = Join-Path $root ("worker-{0}.{1}.err.log" -f $i, $runId)
    $workerArgs = @('--vanilla', ('"' + $workerScript + '"'), ('"' + $dir + '"'), "$i", "$Workers", $mode)
    $p = Start-Process -FilePath $rscript -ArgumentList $workerArgs -WorkingDirectory $repo -WindowStyle Hidden -PassThru -RedirectStandardOutput $stdout -RedirectStandardError $stderr
    $children += $p
    [StudyJob]::Assign($job, $p.Handle)
    $p.ProcessorAffinity = [IntPtr]([long]1 -shl $cores[$i - 1])
    $p.PriorityClass = 'BelowNormal'
  }
  do {
    Start-Sleep -Seconds 10
    $alive = @($children | Where-Object { -not $_.HasExited })
    $failed = @($children | Where-Object { $_.HasExited -and $_.ExitCode -ne 0 })
    $shards = @(Get-ChildItem -LiteralPath $root -Filter '*.rds' -File -Recurse).Count
    $processes = @(Get-CimInstance Win32_Process | Select-Object ProcessId, ParentProcessId)
    $ids = @($alive | ForEach-Object { [int]$_.Id })
    do {
      $new = @($processes | Where-Object { $_.ParentProcessId -in $ids -and $_.ProcessId -notin $ids } | ForEach-Object { [int]$_.ProcessId })
      $ids += $new
    } while ($new.Count)
    $private = if ($ids.Count) { (Get-Process -Id $ids -ErrorAction SilentlyContinue | Measure-Object -Property PrivateMemorySize64 -Sum).Sum } else { 0 }
    Write-Output ("elapsed={0:n0}s active={1} shards={2}/{3} active-private-MiB={4:n1}" -f $watch.Elapsed.TotalSeconds, $alive.Count, $shards, $expectedShards, ($private / 1MB))
    if ($failed.Count) { throw 'A study worker failed; check its logs. Completed shards are retained.' }
    if ($watch.Elapsed.TotalMinutes -ge $WallMinutes -and $alive.Count) { throw 'Wall-clock limit reached; completed shards are retained.' }
  } while ($alive.Count)
  foreach ($p in $children) { $p.WaitForExit(); if ($p.ExitCode -ne 0) { throw 'A worker failed.' } }
  if ($shards -ne $expectedShards) { throw "Expected $expectedShards shards; found $shards." }
  Write-Output ("COMPLETED elapsed={0:n1}s shards={1}" -f $watch.Elapsed.TotalSeconds, $shards)
} finally {
  [void][StudyJob]::CloseHandle($job)
}
