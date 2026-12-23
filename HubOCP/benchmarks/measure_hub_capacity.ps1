#requires -Version 7.4
# One fresh MATLAB process per case. No persistent path or thread changes.
[CmdletBinding()]
param(
    [int[]]$States,
    [int]$Intervals=30,
    [int]$SampleMs=500,
    [int]$ReserveGiB=12,
    [switch]$Adaptive,
    [switch]$VerifyKKT,
    [switch]$Replay,
    [string]$Reference='',
    [switch]$Interior,
    [switch]$CasadiOpenBlas,
    [string]$Output='capacity',
    [string]$OutputRoot=(Join-Path $PSScriptRoot 'results'),
    [hashtable]$Options=@{},
    [hashtable]$Control=@{},
    [ValidateCount(2,2)][double[]]$InitialDesign=@(0.25,0.55),
    [ValidateRange(1,256)][int]$OmpThreads=1,
    [ValidateRange(1,16)][int]$BlasThreads=1,
    [ValidateRange(0,86400)][int]$MaxSeconds=0,
    [string]$VTuneExe=''
)
$ErrorActionPreference='Stop'
if ($Output -notmatch '^[A-Za-z0-9_-]+$' -or $SampleMs -lt 100 -or $ReserveGiB -lt 4 -or $Intervals -lt 1) { throw 'Invalid run settings' }
$root=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
# Without -States use the pinned research case. Explicit -States retains
# the general-purpose runner with its conservative solver defaults.
if(!$PSBoundParameters.ContainsKey('States')){
    $b=Get-Content -LiteralPath (Join-Path $root '+hubocp/benchmark.json') -Raw | ConvertFrom-Json -AsHashtable
    $States=@([int]$b.nx)
    if(!$PSBoundParameters.ContainsKey('Intervals')){$Intervals=if($Adaptive){$b.adaptiveStart}else{$b.intervals}}
    if(!$PSBoundParameters.ContainsKey('InitialDesign')){$InitialDesign=$b.initialDesign}
    if($Adaptive){
        $settings=$b.control
        foreach($key in $Control.Keys){$settings[$key]=$Control[$key]}
        $Control=$settings
    }
    if(!$PSBoundParameters.ContainsKey('OmpThreads')){$OmpThreads=$b.ompThreads}
    if(!$PSBoundParameters.ContainsKey('BlasThreads')){$BlasThreads=$b.blasThreads}
    if(!$PSBoundParameters.ContainsKey('ReserveGiB')){$ReserveGiB=$b.reserveGiB}
    if(!$PSBoundParameters.ContainsKey('CasadiOpenBlas')){$CasadiOpenBlas=$b.casadiOpenBlas}
    if(!$PSBoundParameters.ContainsKey('VerifyKKT')){$VerifyKKT=$true}
    if(!$PSBoundParameters.ContainsKey('Replay')){$Replay=$true}
    if(!$PSBoundParameters.ContainsKey('Output')){$Output=$b.name+'_'+(Get-Date -Format 'yyyyMMdd_HHmmss_fff')}
    $merged=$b.options
    foreach($key in $Options.Keys){
        if($key -eq 'ipopt'){
            if($Options.ipopt.linear_solver -and $Options.ipopt.linear_solver -ne 'ma57'){
                foreach($field in @($merged.ipopt.Keys | Where-Object {$_ -like 'ma57_*'})){$merged.ipopt.Remove($field)}
            }
            foreach($field in $Options.ipopt.Keys){$merged.ipopt[$field]=$Options.ipopt[$field]}
        } else {$merged[$key]=$Options[$key]}
    }
    if($merged.graph -ne 'mx' -and !$Options.ContainsKey('separateParameters')){$merged.separateParameters=$false}
    $Options=$merged
}
if(!$States -or $Output -notmatch '^[A-Za-z0-9_-]+$'){throw 'Invalid case or output name.'}
$folder=Join-Path ([IO.Path]::GetFullPath($OutputRoot,$PWD.Path)) $Output
$exe=(Get-Command 'matlab.exe' -CommandType Application | Select-Object -First 1).Source
$matlab64=Join-Path (Split-Path -Parent $exe) 'win64/MATLAB.exe'
$profile=($VTuneExe.Length -gt 0)
if($Reference){
    $Reference=(Resolve-Path -LiteralPath $Reference -ErrorAction Stop).Path
    if(!(Test-Path -LiteralPath (Join-Path $Reference 'solution.mat') -PathType Leaf)){throw 'Missing reference solution.mat'}
}
if($profile -and (!(Test-Path -LiteralPath $VTuneExe -PathType Leaf) -or !(Test-Path -LiteralPath $matlab64 -PathType Leaf))){throw 'VTune and the 64-bit MATLAB executable are required.'}
$childEnvironment=@{OMP_NUM_THREADS="$OmpThreads";OMP_DYNAMIC='FALSE';OPENBLAS_NUM_THREADS="$BlasThreads";MKL_NUM_THREADS="$BlasThreads"}
if(!$PSBoundParameters.ContainsKey('States')){$childEnvironment.HUB_IPOPT_VERSION=$b.ipoptVersion}
if($CasadiOpenBlas){
    if($env:HUB_IPOPT_VERSION -and $env:HUB_IPOPT_VERSION -ne '3.14.20'){throw 'This OpenBLAS pair was validated for the MSYS2 build of Ipopt 3.14.20.'}
    $childEnvironment.HUB_IPOPT_VERSION='3.14.20'
}
$cores=[Environment]::ProcessorCount
$ci=[Globalization.CultureInfo]::InvariantCulture
if (-not ('HubCapacityResource' -as [type])) {
Add-Type -TypeDefinition @'
using System;
using System.Runtime.InteropServices;
public static class HubCapacityResource {
 [StructLayout(LayoutKind.Sequential)]
 public struct Io {
   public ulong ReadOps,WriteOps,OtherOps,ReadBytes,WriteBytes,OtherBytes;
 }
 [StructLayout(LayoutKind.Sequential)]
 public struct Memory {
   public uint length,load;
   public ulong totalPhys,availPhys,totalPage,availPage,totalVirt,availVirt,availExtended;
 }
 [DllImport("kernel32.dll")] static extern bool GetProcessIoCounters(IntPtr p, out Io data);
 [DllImport("kernel32.dll")] static extern bool GetSystemTimes(out ulong idle,out ulong kernel,out ulong user);
 [DllImport("kernel32.dll")] static extern bool GlobalMemoryStatusEx(ref Memory data);
 public static ulong[] Get(IntPtr handle) {
   ulong idle, kernel, user; Io io; Memory m=new Memory();m.length=(uint)Marshal.SizeOf(m);
   if (!GetSystemTimes(out idle,out kernel,out user) || !GlobalMemoryStatusEx(ref m) ||
       !GetProcessIoCounters(handle,out io)) throw new InvalidOperationException("Sampling failed");
   return new ulong[]{idle,kernel+user,m.totalPhys,m.availPhys,m.availPage,io.ReadBytes,io.WriteBytes};
 }
}
'@
}
function Get-HubCounterSample([Diagnostics.Process]$Target) {
    $Target.Refresh()
    $v=[HubCapacityResource]::Get($Target.Handle)
    return [pscustomobject][ordered]@{
        UTC_ms=[DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds()
        CPU_s=$Target.TotalProcessorTime.TotalSeconds
        WorkingSetBytes=$Target.WorkingSet64
        PrivateBytes=$Target.PrivateMemorySize64
        PeakWSBytes=$Target.PeakWorkingSet64
        PhysicalBytes=$v[2]
        AvailBytes=$v[3]
        CommitHeadroomBytes=$v[4]
        ReadBytes=$v[5]
        WriteBytes=$v[6]
        IdleTicks=$v[0]
        SystemTicks=$v[1]
    }
}
function Get-HubDiskTotals {
    $physical=Get-CimInstance -ClassName Win32_PerfRawData_PerfDisk_PhysicalDisk -Filter "Name='_Total'" -ErrorAction SilentlyContinue
    if ($null -ne $physical) { return [pscustomobject]@{Read=[long]$physical.DiskReadBytesPerSec;Write=[long]$physical.DiskWriteBytesPerSec} }
}
function Get-HubUsageWindow($Rows,$Begin,$End,$Threads) {
    $duration=([double]$End.UTC_ms-[double]$Begin.UTC_ms)/1000
    $work=[double]$End.Cpu_s-[double]$Begin.Cpu_s
    $slice=@($Rows | Where-Object {$_.UTC_ms -ge [long]$Begin.UTC_ms -and $_.UTC_ms -le [long]$End.UTC_ms})
    if ($slice.Count -lt 2) {return $null}
    $peakCPU=0.0;$peakSys=0.0
    for($j=1;$j -lt $slice.Count;$j++){
        $cur=$slice[$j];$last=$slice[$j-1]
        $milliseconds=$cur.UTC_ms-$last.UTC_ms
        if($milliseconds -gt 0){
            $peakCPU=[Math]::Max($peakCPU,100000.0*($cur.CPU_s-$last.CPU_s)/$milliseconds/$Threads)
        }
        $ticks=$cur.SystemTicks-$last.SystemTicks
        if($ticks -gt 0){$peakSys=[Math]::Max($peakSys,100*(1-($cur.IdleTicks-$last.IdleTicks)/$ticks))}
    }
    $peakWS=($slice|Measure-Object -Property WorkingSetBytes -Maximum).Maximum
    $last=$slice[-1];$first=$slice[0]
    $sysCPU=100*(1-($last.IdleTicks-$first.IdleTicks)/($last.SystemTicks-$first.SystemTicks))
    return [pscustomobject][ordered]@{
        Seconds=$duration; Samples=$slice.Count; LogicalCores=$Threads
        ProcessCPU_s=$work; MeanCores=$work/$duration; MeanCPU_pct=100*$work/$duration/$Threads
        PeakCPU_pct=$peakCPU; SystemMeanCPU_pct=$sysCPU; SystemPeakCPU_pct=$peakSys
        PeakWorkingSet_GiB=$peakWS/1GB; MaxPrivate_GiB=($slice|Measure-Object -Property PrivateBytes -Maximum).Maximum/1GB
        SystemPeakUsed_GiB=($first.PhysicalBytes-($slice|Measure-Object -Property AvailBytes -Minimum).Minimum)/1GB
        MinimumCommitHeadroom_GiB=($slice|Measure-Object -Property CommitHeadroomBytes -Minimum).Minimum/1GB
        ProcessRead_MiB=($last.ReadBytes-$first.ReadBytes)/1MB; ProcessWrite_MiB=($last.WriteBytes-$first.WriteBytes)/1MB
    }
}
foreach($n in $States){
    if($n -lt 2){throw 'Need two or more differential states.'}
    $target=Join-Path $folder "n$($n)_k$Intervals"
    if(Test-Path -LiteralPath $target){throw "Run folder already exists $target"}
    $null=New-Item -ItemType Directory -Path $target -Force
    $inputPath=$target.Replace("'","''")
    $useAdaptive=if($Adaptive){'true'}else{'false'}
    $request=Join-Path $target 'request.json'
    @{options=$Options;control=$Control;verifyKKT=[bool]$VerifyKKT;interior=[bool]$Interior;
      replay=([bool]$Replay -or [bool]$Reference);reference=$Reference;initialDesign=$InitialDesign} | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath $request -Encoding utf8
    $startup="restoredefaultpath;addpath(pwd,fullfile(pwd,'benchmarks'));"
    if($CasadiOpenBlas){$startup+="setenv('HUB_LINALG_DIR',hubocp.prepareOpenBlas());"}
    $cmd=$startup+"out='$inputPath';job=jsondecode(fileread(fullfile(out,'request.json')));capacity_hub_case(out,$n,$Intervals,$useAdaptive,job);"
    $params=@('-wait','-sd',('"'+$root+'"'),'-batch',('"'+$cmd+'"'))
    $program=$exe
    if($profile){
        $program=$VTuneExe
        $raw=Join-Path $target 'vtune'
        $params=@('-collect','hotspots','-knob','sampling-mode=sw','-knob','enable-characterization-insights=false',
            '-mrte-mode=native','-no-follow-child','-start-paused','-finalization-mode=full','-result-dir',('"'+$raw+'"'),
            '--',('"'+$matlab64+'"'),'-sd',('"'+$root+'"'),'-batch',('"'+$cmd+'"'))
    }
    $pidPath=Join-Path $target 'pid.txt'
    $start=Get-Date
    $launcher=Start-Process -FilePath $program -ArgumentList $params -PassThru -WindowStyle Hidden -WorkingDirectory $root -Environment $childEnvironment -RedirectStandardOutput (Join-Path $target 'stdout.log') -RedirectStandardError (Join-Path $target 'stderr.log')
    while(-not (Test-Path -LiteralPath $pidPath) -and -not $launcher.HasExited){
        Start-Sleep -Milliseconds 250
    }
    if(-not (Test-Path -LiteralPath $pidPath)){throw "MATLAB startup failed. See $target"}
    $actual=[int](Get-Content -LiteralPath $pidPath -Raw)
    $process=Get-Process -Id $actual
    if($process.ProcessName -ne 'MATLAB' -or $process.StartTime -lt $start.AddSeconds(-2) -or
       -not $process.Path.StartsWith((Split-Path -Parent $exe),[StringComparison]::OrdinalIgnoreCase)){
        throw 'New MATLAB PID does not match the executable.'
    }
    $parent=Get-CimInstance Win32_Process -Filter "ProcessId=$actual"
    if($process.Id -ne $launcher.Id -and $parent.ParentProcessId -ne $launcher.Id -and !$parent.CommandLine.Contains($target)){throw 'Process ownership check failed.'}
    $diskStart=Get-HubDiskTotals
    $rows=[Collections.Generic.List[object]]::new()
    $guard=$false;$timedOut=$false
    $file=Join-Path $target 'resources.csv'
    $writer=[IO.StreamWriter]::new($file,$false,[Text.UTF8Encoding]::new($false))
    try {
        $first=Get-HubCounterSample $process
        $writer.WriteLine(($first.PSObject.Properties.Name -join ','))
        $rows.Add($first)
        $writer.WriteLine(($first.PSObject.Properties.Value -join ','))
        $writer.Flush()
        if([Math]::Min([double]$first.AvailBytes,[double]$first.CommitHeadroomBytes) -lt $ReserveGiB*1GB){throw 'Not enough free memory to safely begin.'}
        Write-Output "Started nx=$n K=$Intervals MATLAB=$actual"
        if($profile){
            & $VTuneExe -r $raw -command resume 2>&1 | Set-Content -LiteralPath (Join-Path $target 'resume.log')
            if($LASTEXITCODE -ne 0){throw 'VTune did not resume the collection.'}
        }
        $clock=[Diagnostics.Stopwatch]::StartNew()
        [IO.File]::WriteAllText((Join-Path $target 'go.flag'),'go')
        while(-not $process.HasExited){
            try {$r=Get-HubCounterSample $process} catch {if($process.HasExited){break}else{throw}}
            $writer.WriteLine(($r.PSObject.Properties.Value -join ','))
            $rows.Add($r)
            if(($rows.Count % 10) -eq 0){$writer.Flush()}
            if((Test-Path -LiteralPath (Join-Path $target 'result.json')) -or (Test-Path -LiteralPath (Join-Path $target 'failure.txt'))){break}
            $timedOut=$MaxSeconds -gt 0 -and $clock.Elapsed.TotalSeconds -gt $MaxSeconds
            if($timedOut -or [Math]::Min([double]$r.AvailBytes,[double]$r.CommitHeadroomBytes) -lt $ReserveGiB*1GB ){
                # Only the dedicated child launched above. Never stop another MATLAB.
                $guard=$true
                $process.Kill()
                break
            }
            Start-Sleep -Milliseconds $SampleMs
        }
    } finally {$writer.Dispose()}
    $launcher.WaitForExit()
    $diskEnd=Get-HubDiskTotals
    $stages=Import-Csv -LiteralPath (Join-Path $target 'stages.csv')
    $markers=@{}
    foreach($row in $stages){$markers[$row.Stage]=$row}
    $summary=[ordered]@{nx=$n;intervals=$Intervals;PID=$actual;ExitCode=$launcher.ExitCode;ReserveGiB=$ReserveGiB;GuardStop=$guard;SampleMs=$SampleMs
        OmpThreads=$OmpThreads;BlasThreads=$BlasThreads;TimeLimit=$MaxSeconds;TimedOut=$timedOut;Profiled=$profile
        PhysicalGiB=$first.PhysicalBytes/1GB;InitialFreeGiB=$first.AvailBytes/1GB;InitialCommitHeadroomGiB=$first.CommitHeadroomBytes/1GB
        PeakProcessGiB=($rows|Measure-Object -Property PeakWSBytes -Maximum).Maximum/1GB
        SessionReadMiB=($rows[-1].ReadBytes-$first.ReadBytes)/1MB;SessionWriteMiB=($rows[-1].WriteBytes-$first.WriteBytes)/1MB
        SessionSystemDiskReadMiB=($diskEnd.Read-$diskStart.Read)/1MB;SessionSystemDiskWriteMiB=($diskEnd.Write-$diskStart.Write)/1MB}
    if($markers.ContainsKey('verify')){
        $summary.buildAndSolve=Get-HubUsageWindow $rows $markers.start $markers.verify $cores
        if($Adaptive){
            $summary.refine=Get-HubUsageWindow $rows $markers.refine $markers.verify $cores
        } else {
            $summary.solve=Get-HubUsageWindow $rows $markers.solve $markers.verify $cores
        }
    }
    $resultFile=Join-Path $target 'result.json'
    if(Test-Path -LiteralPath $resultFile) {
        $summary.outcome=Get-Content -LiteralPath $resultFile -Raw | ConvertFrom-Json
        $summary.solutionMiB=(Get-Item -LiteralPath (Join-Path $target 'solution.mat')).Length/1MB
    }
    $summary.passed=(!$guard -and $launcher.ExitCode -eq 0 -and [bool]$summary.outcome.passed)
    if($Replay -or $Reference){
        $replayFile=Join-Path $target 'replay.json'
        if(Test-Path -LiteralPath $replayFile){$summary.replay=Get-Content -LiteralPath $replayFile -Raw | ConvertFrom-Json}
        $summary.passed=($summary.passed -and [bool]$summary.replay.passed)
    }
    $summary|ConvertTo-Json -Depth 6|Set-Content -LiteralPath (Join-Path $target 'usage.json') -Encoding utf8
    Write-Output "Completed nx=$n passed=$($summary.passed) timeWithAudit=$($summary.outcome.elapsedWithAudit_s) peakGiB=$($summary.PeakProcessGiB) guard=$guard"
    if(-not $summary.passed){throw "Case did not pass. See $target"}
    if($profile){
        foreach($level in @('module','function','thread')){
            $csv=Join-Path $target "hotspots-$level.csv"
            & $VTuneExe -report hotspots -r $raw -group-by $level -format=csv -csv-delimiter=comma -report-output $csv 2>&1 | Set-Content -LiteralPath (Join-Path $target "report-$level.log")
            if($LASTEXITCODE -ne 0 -or -not (Test-Path -LiteralPath $csv) -or !(Import-Csv -LiteralPath $csv | Select-Object -First 1)){throw "Missing VTune $level evidence."}
        }
    }
}
