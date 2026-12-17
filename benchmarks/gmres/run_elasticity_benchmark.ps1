<#
.SYNOPSIS
Runs isolated elasticity benchmark cases with sampled resource limits.
.DESCRIPTION
Runs one process at a time and records its output, exit status, elapsed time,
and sampled peak private and working-set memory in the output directory.
A Windows job object enforces a per-process committed-memory limit before the
benchmark starts. Time and available physical-memory limits are sampled.
Existing output files are never overwritten.
.PARAMETER Executable
Absolute path to the release benchmark executable.
.PARAMETER OutputDirectory
Directory for the per-case output and results.csv. Existing results are rejected.
.PARAMETER Grids
Interior nodes per dimension; 44, 56, and 69 yield 255552, 526848, and
985527 DOFs, respectively.
.PARAMETER Methods
Selected methods: amg, amg-indexed, amg-scatter, ilut, chol, chol-geo,
chol-compact, chol-geo-compact, and pardiso (when enabled).
.PARAMETER Threads
OpenMP thread counts to test.
.PARAMETER MaxSeconds
Maximum elapsed seconds per case, including assembly.
.PARAMETER MaxPrivateMiB
Maximum process committed memory per case, in MiB.
.PARAMETER MinFreeMiB
Minimum available physical memory, in MiB.
#>
param(
    [Parameter(Mandatory = $true)][string]$Executable,
    [Parameter(Mandatory = $true)][string]$OutputDirectory,
    [int[]]$Grids = @(44, 56, 69),
    [ValidateSet('amg', 'amg-indexed', 'amg-scatter', 'ilut', 'chol',
        'chol-geo', 'chol-compact', 'chol-geo-compact', 'pardiso')]
    [string[]]$Methods = @('amg', 'ilut', 'chol'),
    [int[]]$Threads = @(1, 2, 4, 8),
    [int]$MaxSeconds = 600,
    [long]$MaxPrivateMiB = 4096,
    [long]$MinFreeMiB = 1536
)

$ErrorActionPreference = 'Stop'
if ([IntPtr]::Size -ne 8) {
    throw 'The benchmark runner requires 64-bit PowerShell.'
}
if (-not ('ElasticityLimitedProcess' -as [type])) {
    Add-Type -TypeDefinition @'
using System;
using System.ComponentModel;
using System.Diagnostics;
using System.Runtime.InteropServices;
using System.Text;

public sealed class ElasticityLimitedProcess : IDisposable {
    [StructLayout(LayoutKind.Sequential)]
    struct SecurityAttributes {
        public int Length;
        public IntPtr SecurityDescriptor;
        [MarshalAs(UnmanagedType.Bool)] public bool InheritHandle;
    }
    [StructLayout(LayoutKind.Sequential)]
    struct BasicLimits {
        public long ProcessTime, JobTime;
        public uint Flags;
        public UIntPtr MinimumWorkingSet, MaximumWorkingSet;
        public uint ActiveProcesses;
        public UIntPtr Affinity;
        public uint PriorityClass, SchedulingClass;
    }
    [StructLayout(LayoutKind.Sequential)]
    struct IoCounters {
        public ulong ReadOperations, WriteOperations, OtherOperations;
        public ulong ReadBytes, WriteBytes, OtherBytes;
    }
    [StructLayout(LayoutKind.Sequential)]
    struct ExtendedLimits {
        public BasicLimits Basic;
        public IoCounters Io;
        public UIntPtr ProcessMemory, JobMemory, PeakProcessMemory, PeakJobMemory;
    }
    [StructLayout(LayoutKind.Sequential, CharSet = CharSet.Unicode)]
    struct StartupInfo {
        public int Size;
        public string Reserved, Desktop, Title;
        public uint X, Y, XSize, YSize, XCount, YCount, Fill, Flags;
        public ushort ShowWindow, ReservedBytes;
        public IntPtr ReservedPointer, Input, Output, Error;
    }
    [StructLayout(LayoutKind.Sequential)]
    struct ProcessInfo {
        public IntPtr Process, Thread;
        public uint ProcessId, ThreadId;
    }
    [DllImport("kernel32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    static extern IntPtr CreateJobObject(IntPtr attributes, string name);
    [DllImport("kernel32.dll", SetLastError = true)]
    static extern bool SetInformationJobObject(IntPtr job, int kind,
        ref ExtendedLimits limits, int length);
    [DllImport("kernel32.dll", SetLastError = true)]
    static extern bool QueryInformationJobObject(IntPtr job, int kind,
        out ExtendedLimits limits, int length, IntPtr returnLength);
    [DllImport("kernel32.dll", SetLastError = true)]
    static extern bool AssignProcessToJobObject(IntPtr job, IntPtr process);
    [DllImport("kernel32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    static extern IntPtr CreateFile(string name, uint access, uint share,
        ref SecurityAttributes attributes, uint disposition, uint flags,
        IntPtr template);
    [DllImport("kernel32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    static extern bool CreateProcess(string app, StringBuilder command,
        IntPtr processAttributes, IntPtr threadAttributes, bool inheritHandles,
        uint flags, IntPtr environment, string directory, ref StartupInfo startup,
        out ProcessInfo process);
    [DllImport("kernel32.dll", SetLastError = true)]
    static extern uint ResumeThread(IntPtr thread);
    [DllImport("kernel32.dll", SetLastError = true)]
    static extern bool CloseHandle(IntPtr handle);

    IntPtr job;
    public Process Process { get; private set; }
    public string Error { get; private set; }
    public long PeakCommittedBytes() {
        ExtendedLimits limits;
        if (!QueryInformationJobObject(job, 9, out limits,
            Marshal.SizeOf(typeof(ExtendedLimits)), IntPtr.Zero))
            throw new Win32Exception();
        return checked((long)limits.PeakProcessMemory.ToUInt64());
    }
    public void Dispose() {
        if (job != IntPtr.Zero) { CloseHandle(job); job = IntPtr.Zero; }
    }
    static IntPtr Open(string path, uint access, uint disposition) {
        var attributes = new SecurityAttributes {
            Length = Marshal.SizeOf(typeof(SecurityAttributes)),
            InheritHandle = true
        };
        IntPtr result = CreateFile(path, access, 1, ref attributes,
            disposition, 0x80, IntPtr.Zero);
        if (result == new IntPtr(-1)) throw new Win32Exception();
        return result;
    }
    public static ElasticityLimitedProcess Start(string executable, string args,
        string stdout, string stderr, long memoryLimit) {
        var result = new ElasticityLimitedProcess();
        IntPtr input = IntPtr.Zero, output = IntPtr.Zero, error = IntPtr.Zero;
        ProcessInfo native = new ProcessInfo();
        try {
            result.job = CreateJobObject(IntPtr.Zero, null);
            if (result.job == IntPtr.Zero) throw new Win32Exception();
            var limits = new ExtendedLimits();
            // Limit process commit and close the job if its owner exits.
            limits.Basic.Flags = 0x100 | 0x2000;
            limits.ProcessMemory = new UIntPtr((ulong)memoryLimit);
            if (!SetInformationJobObject(result.job, 9, ref limits,
                Marshal.SizeOf(typeof(ExtendedLimits)))) throw new Win32Exception();
            input = Open("NUL", 0x80000000, 3);
            output = Open(stdout, 0x40000000, 1);
            error = Open(stderr, 0x40000000, 1);
            var startup = new StartupInfo {
                Size = Marshal.SizeOf(typeof(StartupInfo)), Flags = 0x100,
                Input = input, Output = output, Error = error
            };
            var command = new StringBuilder("\"" + executable + "\" " + args);
            // The child cannot allocate before it is assigned to the job.
            if (!CreateProcess(executable, command, IntPtr.Zero, IntPtr.Zero,
                true, 0x08000004, IntPtr.Zero, null, ref startup, out native))
                throw new Win32Exception();
            result.Process = Process.GetProcessById((int)native.ProcessId);
            var heldHandle = result.Process.Handle;
            if (!AssignProcessToJobObject(result.job, native.Process)) {
                result.Error = new Win32Exception().Message;
            } else if (ResumeThread(native.Thread) == 0xffffffff) {
                result.Error = new Win32Exception().Message;
            }
            return result;
        } catch (Exception ex) {
            if (native.ProcessId != 0) {
                if (result.Process == null)
                    result.Process = Process.GetProcessById((int)native.ProcessId);
                result.Error = ex.Message;
                return result;
            }
            result.Dispose();
            throw;
        } finally {
            if (native.Thread != IntPtr.Zero) CloseHandle(native.Thread);
            if (native.Process != IntPtr.Zero) CloseHandle(native.Process);
            if (input != IntPtr.Zero) CloseHandle(input);
            if (output != IntPtr.Zero) CloseHandle(output);
            if (error != IntPtr.Zero) CloseHandle(error);
        }
    }
}
'@
}
if (-not (Test-Path -LiteralPath $Executable -PathType Leaf)) {
    throw "Benchmark executable not found: $Executable"
}
if ($MaxSeconds -lt 1 -or $MaxPrivateMiB -lt 1 -or $MinFreeMiB -lt 1) {
    throw 'Resource limits must be positive.'
}
if (@($Grids | Where-Object { $_ -lt 2 -or $_ -gt 1000 }).Count -gt 0 -or
    @($Threads | Where-Object { $_ -lt 1 }).Count -gt 0) {
    throw 'Grid and thread counts must be positive and within benchmark bounds.'
}
if (-not (Test-Path -LiteralPath $OutputDirectory)) {
    New-Item -ItemType Directory -Path $OutputDirectory | Out-Null
}
$resultsPath = Join-Path $OutputDirectory 'results.csv'
if (Test-Path -LiteralPath $resultsPath) {
    throw "Results already exist: $resultsPath"
}
$env:OMP_DYNAMIC = 'FALSE'
$env:OMP_PROC_BIND = 'TRUE'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:MKL_DYNAMIC = 'FALSE'
$rows = @()

foreach ($grid in $Grids) {
    foreach ($method in $Methods) {
        foreach ($threadCount in $Threads) {
            $stem = "g${grid}_${method}_t${threadCount}"
            $stdout = Join-Path $OutputDirectory "$stem.out.txt"
            $stderr = Join-Path $OutputDirectory "$stem.err.txt"
            if ((Test-Path -LiteralPath $stdout) -or
                (Test-Path -LiteralPath $stderr)) {
                throw "Output files already exist for $stem."
            }
            $freeMiB = [long]((Get-CimInstance Win32_OperatingSystem).
                FreePhysicalMemory / 1024)
            if ($freeMiB -lt ($MinFreeMiB + 256)) {
                throw "Only $freeMiB MiB is free; refusing to start $stem."
            }
            $env:OMP_NUM_THREADS = [string]$threadCount
            if ($method -eq 'pardiso') {
                $env:MKL_NUM_THREADS = [string]$threadCount
            } else {
                $env:MKL_NUM_THREADS = '1'
            }
            Write-Output "Starting $stem; available physical memory $freeMiB MiB"
            $timer = [System.Diagnostics.Stopwatch]::StartNew()
            $run = [ElasticityLimitedProcess]::Start(
                (Resolve-Path -LiteralPath $Executable).Path,
                "$grid $method",
                [System.IO.Path]::GetFullPath($stdout),
                [System.IO.Path]::GetFullPath($stderr),
                $MaxPrivateMiB * 1MB
            )
            $process = $run.Process
            if ($run.Error) {
                try {
                    Stop-Process -Id $process.Id
                    $process.WaitForExit()
                } finally {
                    $run.Dispose()
                }
                throw "Could not enforce the memory limit: $($run.Error)"
            }
            $reason = 'completed'
            $peakPrivate = 0L
            $peakWorking = 0L
            $minimumFree = $freeMiB
            $nextMemoryCheck = 0.0
            try {
                while ($true) {
                    $process.Refresh()
                    if ($process.HasExited) { break }
                    $peakPrivate = [math]::Max($peakPrivate, $process.PrivateMemorySize64)
                    $peakWorking = [math]::Max($peakWorking, $process.WorkingSet64)
                    if ($timer.Elapsed.TotalSeconds -ge $nextMemoryCheck) {
                        $freeMiB = [long]((Get-CimInstance Win32_OperatingSystem).
                            FreePhysicalMemory / 1024)
                        $minimumFree = [math]::Min($minimumFree, $freeMiB)
                        $nextMemoryCheck = $timer.Elapsed.TotalSeconds + 2.0
                    }
                    if ($peakPrivate -ge ($MaxPrivateMiB * 1MB)) {
                        $reason = 'private_memory_limit'
                    } elseif ($freeMiB -lt $MinFreeMiB) {
                        $reason = 'system_memory_reserve'
                    } elseif ($timer.Elapsed.TotalSeconds -ge $MaxSeconds) {
                        $reason = 'time_limit'
                    }
                    if ($reason -ne 'completed') {
                        Stop-Process -Id $process.Id -ErrorAction SilentlyContinue
                        if (-not $process.WaitForExit(5000)) {
                            throw "Could not terminate benchmark process $($process.Id)."
                        }
                        break
                    }
                    Start-Sleep -Milliseconds 250
                }
                $process.WaitForExit()
                $jobPeak = $run.PeakCommittedBytes()
                $exitCode = $process.ExitCode
            } finally {
                try {
                    $process.Refresh()
                    if (-not $process.HasExited) {
                        Stop-Process -Id $process.Id
                        if (-not $process.WaitForExit(5000)) {
                            throw "Could not terminate benchmark process $($process.Id)."
                        }
                    }
                } finally {
                    $run.Dispose()
                }
            }
            $timer.Stop()
            if ($reason -eq 'completed' -and $exitCode -ne 0) {
                $reason = 'process_failure'
            }
            $rows += [pscustomobject]@{
                grid = $grid
                dofs = 3 * [long]$grid * $grid * $grid
                method = $method
                threads = $threadCount
                outcome = $reason
                exit_code = $exitCode
                elapsed_seconds = [math]::Round($timer.Elapsed.TotalSeconds, 2)
                job_peak_committed_mib = [math]::Round($jobPeak / 1MB, 1)
                sampled_peak_private_mib = [math]::Round($peakPrivate / 1MB, 1)
                sampled_peak_working_mib = [math]::Round($peakWorking / 1MB, 1)
                sampled_min_free_mib = $minimumFree
                stdout = "$stem.out.txt"
                stderr = "$stem.err.txt"
            }
            $rows | Export-Csv -LiteralPath $resultsPath -NoTypeInformation
            Write-Output "$stem : $reason, $([math]::Round($timer.Elapsed.TotalSeconds, 2)) s"
        }
    }
}
