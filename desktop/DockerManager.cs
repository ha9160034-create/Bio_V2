using System.Diagnostics;
using System.Net;
using System.Net.Sockets;
using System.Text;

namespace BIOBIO.Desktop;

public sealed class DockerNotInstalledException : Exception
{
    public DockerNotInstalledException(string message) : base(message) { }
}

public sealed class ContainerStartupException : Exception
{
    public string ContainerLogs { get; }

    public ContainerStartupException(string message, string containerLogs) : base(message)
    {
        ContainerLogs = containerLogs;
    }
}

public sealed class DockerManager
{
    public const string ImageName = "hassancreator/biobio-app:1.1.0";
    public const string ImageDigestFile = "biobio-image.digest";
    public const string ContainerName = "biobio_desktop_instance";
    public const string DockerDownloadUrl = "https://www.docker.com/products/docker-desktop/";

    private string? _dockerExe;
    private int _containerStarted;
    private int _cleanupDone;

    public string DataRootDir { get; }
    public string DockingDir { get; }
    public string MdDir { get; }
    public int AssignedPort { get; private set; }

    public DockerManager()
    {
        string docs = Environment.GetFolderPath(Environment.SpecialFolder.MyDocuments);
        if (string.IsNullOrWhiteSpace(docs))
        {
            docs = Environment.GetFolderPath(Environment.SpecialFolder.UserProfile);
        }

        DataRootDir = Path.Combine(docs, "BIOBIO");
        DockingDir = Path.Combine(DataRootDir, "docking_runs");
        MdDir = Path.Combine(DataRootDir, "md_runs");
    }

    public static string? FindDockerExe()
    {
        // 1. Search PATH
        string? pathEnv = Environment.GetEnvironmentVariable("PATH");
        if (!string.IsNullOrWhiteSpace(pathEnv))
        {
            foreach (string rawDir in pathEnv.Split(Path.PathSeparator, StringSplitOptions.RemoveEmptyEntries))
            {
                try
                {
                    string dir = rawDir.Trim().Trim('"');
                    if (string.IsNullOrWhiteSpace(dir)) continue;
                    string candidate = Path.Combine(dir, "docker.exe");
                    if (File.Exists(candidate))
                    {
                        return candidate;
                    }
                }
                catch
                {
                    // Ignore malformed PATH entries
                }
            }
        }

        // 2. Search well-known Docker Desktop install locations
        string programFiles = Environment.GetFolderPath(Environment.SpecialFolder.ProgramFiles);
        string localAppData = Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData);

        string[] knownPaths =
        {
            Path.Combine(programFiles, "Docker", "Docker", "resources", "bin", "docker.exe"),
            Path.Combine(localAppData, "Programs", "DockerDesktop", "resources", "bin", "docker.exe"),
            Path.Combine(localAppData, "DockerDesktop", "resources", "bin", "docker.exe"),
        };

        foreach (string path in knownPaths)
        {
            if (!string.IsNullOrWhiteSpace(path) && File.Exists(path))
            {
                return path;
            }
        }

        return null;
    }

    public static string? FindDockerDesktopExe()
    {
        string programFiles = Environment.GetFolderPath(Environment.SpecialFolder.ProgramFiles);
        string localAppData = Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData);

        string[] knownPaths =
        {
            Path.Combine(programFiles, "Docker", "Docker", "Docker Desktop.exe"),
            Path.Combine(localAppData, "Programs", "DockerDesktop", "Docker Desktop.exe"),
            Path.Combine(localAppData, "Docker", "Docker Desktop.exe"),
        };

        foreach (string path in knownPaths)
        {
            if (!string.IsNullOrWhiteSpace(path) && File.Exists(path))
            {
                return path;
            }
        }

        return null;
    }

    public async Task EnsureEngineRunningAsync(IProgress<(string Status, string Detail)> progress, CancellationToken ct)
    {
        _dockerExe = FindDockerExe();
        string? dockerDesktopExe = FindDockerDesktopExe();

        if (_dockerExe is null && dockerDesktopExe is null)
        {
            throw new DockerNotInstalledException(
                "Docker Desktop is not installed on this PC. BIOBIO requires Docker Desktop once to run its scientific simulation engine (GROMACS, AutoDock Vina, and ACPYPE).");
        }

        if (_dockerExe is not null)
        {
            progress.Report(("Checking Docker engine...", "Verifying Docker daemon status"));
            var (ok, _) = await CheckDockerInfoAsync(_dockerExe, ct);
            if (ok)
            {
                return;
            }
        }

        if (dockerDesktopExe is null)
        {
            throw new InvalidOperationException(
                "Docker CLI was found, but the Docker engine is not running and Docker Desktop.exe could not be located.\n\nPlease start Docker manually and reopen BIOBIO.");
        }

        progress.Report(("Starting Docker Desktop...", "Launching Docker Desktop automatically (no admin prompt needed)"));

        try
        {
            using var _ = Process.Start(new ProcessStartInfo
            {
                FileName = dockerDesktopExe,
                UseShellExecute = true
            });
        }
        catch (Exception ex)
        {
            throw new InvalidOperationException($"Failed to launch Docker Desktop:\n{ex.Message}", ex);
        }

        const int maxWaitSeconds = 90;
        var sw = Stopwatch.StartNew();

        while (sw.Elapsed.TotalSeconds < maxWaitSeconds)
        {
            ct.ThrowIfCancellationRequested();

            int elapsed = (int)sw.Elapsed.TotalSeconds;
            progress.Report((
                "Waiting for Docker Engine to start...",
                $"Docker Desktop is initializing ({elapsed}s / {maxWaitSeconds}s). You can click Cancel at any time."));

            _dockerExe ??= FindDockerExe();
            if (_dockerExe is not null)
            {
                var (ok, _) = await CheckDockerInfoAsync(_dockerExe, ct);
                if (ok)
                {
                    return;
                }
            }

            await Task.Delay(TimeSpan.FromSeconds(2), ct);
        }

        throw new TimeoutException(
            "Docker Desktop was launched, but the Docker Engine did not become ready within 90 seconds.\n\n" +
            "Please check the Docker Desktop icon in the Windows system tray to ensure it finished starting, then reopen BIOBIO.");
    }

    public async Task EnsureImagePresentAsync(IProgress<(string Status, string Detail)> progress, CancellationToken ct)
    {
        string dockerExe = RequireDockerExe();
        progress.Report(("Checking simulation engine image...", ImageName));

        var inspect = await RunCommandAsync(dockerExe, $"image inspect {ImageName}", ct);
        if (inspect.ExitCode == 0)
        {
            return;
        }

        progress.Report((
            "Downloading BIOBIO simulation engine (first run only)...",
            $"Pulling {ImageName} — this may take several minutes depending on your internet speed."));

        var pullResult = await RunCommandStreamingAsync(
            dockerExe,
            $"pull {ImageName}",
            line =>
            {
                string trimmed = line.Trim();
                if (!string.IsNullOrEmpty(trimmed))
                {
                    progress.Report(("Downloading BIOBIO simulation engine (first run only)...", trimmed));
                }
            },
            ct);

        if (pullResult.ExitCode != 0)
        {
            string err = string.IsNullOrWhiteSpace(pullResult.StdErr) ? pullResult.StdOut : pullResult.StdErr;
            throw new InvalidOperationException($"Failed to download simulation engine image ({ImageName}):\n\n{err.Trim()}");
        }
    }

    /// <summary>
    /// Fail-closed digest verification when a release ships a biobio-image.digest sidecar next to BIOBIO.exe.
    /// When no sidecar is present, runs cleanly in normal mode.
    /// </summary>
    public async Task<(bool Ok, string Detail)> VerifyPinnedImageAsync(CancellationToken ct)
    {
        string sidecar = Path.Combine(AppContext.BaseDirectory, ImageDigestFile);
        if (!File.Exists(sidecar))
        {
            return (true, $"normal mode: no {ImageDigestFile}");
        }

        string rawSidecar;
        try
        {
            rawSidecar = (await File.ReadAllTextAsync(sidecar, ct)).Trim();
        }
        catch (Exception ex)
        {
            return (false, $"could not read {ImageDigestFile}: {ex.Message}");
        }

        string expected = DigestOnly(rawSidecar);
        if (expected.Length == 0)
        {
            return (false, "digest sidecar is empty");
        }

        string dockerExe = RequireDockerExe();
        var inspect = await RunCommandAsync(
            dockerExe,
            $"image inspect --format \"{{{{range .RepoDigests}}}}{{{{.}}}}{{{{println}}}}{{{{end}}}}\" {ImageName}",
            ct);

        if (inspect.ExitCode != 0)
        {
            return (false, $"docker image inspect failed: {inspect.StdErr.Trim()}");
        }

        string[] lines = inspect.StdOut
            .Split(new[] { '\r', '\n' }, StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);

        var actualDigests = lines.Select(DigestOnly).Where(d => d.Length > 0).ToList();
        if (actualDigests.Count == 0)
        {
            return (false, $"expected {expected} but image has no RepoDigests");
        }

        if (actualDigests.Any(d => string.Equals(d, expected, StringComparison.OrdinalIgnoreCase)))
        {
            return (true, expected);
        }

        return (false, $"expected {expected} but found {string.Join(", ", actualDigests)}");
    }

    public async Task<int> StartContainerAsync(IProgress<(string Status, string Detail)> progress, CancellationToken ct)
    {
        string dockerExe = RequireDockerExe();

        Directory.CreateDirectory(DataRootDir);
        Directory.CreateDirectory(DockingDir);
        Directory.CreateDirectory(MdDir);

        progress.Report(("Preparing local workspace...", $"Results folder: {DataRootDir}"));

        // Remove any stale container left behind by a previous crash
        await RunCommandAsync(dockerExe, $"rm -f {ContainerName}", ct);

        int port = PickFreeLocalPort();
        AssignedPort = port;

        progress.Report((
            "Starting physics simulation engine...",
            "Launching GROMACS + AutoDock Vina + ACPYPE container on 127.0.0.1:" + port));

        string runArgs =
            $"run -d --name {ContainerName} -p 127.0.0.1:{port}:8501 " +
            $"-v \"{DockingDir}:/app/docking_runs\" " +
            $"-v \"{MdDir}:/app/md_runs\" " +
            ImageName;

        var runResult = await RunCommandAsync(dockerExe, runArgs, ct);
        if (runResult.ExitCode != 0)
        {
            string err = string.IsNullOrWhiteSpace(runResult.StdErr) ? runResult.StdOut : runResult.StdErr;
            throw new InvalidOperationException($"Failed to start the BIOBIO container:\n\n{err.Trim()}");
        }

        Interlocked.Exchange(ref _containerStarted, 1);
        Interlocked.Exchange(ref _cleanupDone, 0);
        return port;
    }

    public async Task WaitForAppReadyAsync(int port, IProgress<(string Status, string Detail)> progress, CancellationToken ct)
    {
        string healthUrl = $"http://127.0.0.1:{port}/_stcore/health";
        using var http = new HttpClient { Timeout = TimeSpan.FromSeconds(3) };

        const int maxWaitSeconds = 120;
        var sw = Stopwatch.StartNew();
        int pollCount = 0;

        while (sw.Elapsed.TotalSeconds < maxWaitSeconds)
        {
            ct.ThrowIfCancellationRequested();
            pollCount++;

            int elapsed = (int)sw.Elapsed.TotalSeconds;
            progress.Report((
                "Initializing BIOBIO interface...",
                $"Waiting for simulation server on 127.0.0.1:{port} ({elapsed}s)"));

            try
            {
                using var resp = await http.GetAsync(healthUrl, ct);
                if (resp.StatusCode == HttpStatusCode.OK)
                {
                    return;
                }
            }
            catch (OperationCanceledException) when (ct.IsCancellationRequested)
            {
                throw;
            }
            catch
            {
                // Server not listening yet
            }

            // Early-crash detection every ~2 seconds (every 4th 500ms poll)
            if (pollCount % 4 == 0)
            {
                bool running = await IsContainerRunningAsync(ct);
                if (!running)
                {
                    string logs = await GetContainerLogsAsync(100, ct);
                    throw new ContainerStartupException(
                        "The BIOBIO simulation container exited unexpectedly during startup.",
                        logs);
                }
            }

            await Task.Delay(500, ct);
        }

        string timeoutLogs = await GetContainerLogsAsync(100, ct);
        throw new ContainerStartupException(
            $"The simulation engine did not respond within {maxWaitSeconds} seconds.",
            timeoutLogs);
    }

    public async Task<string> GetContainerLogsAsync(int tail = 200, CancellationToken ct = default)
    {
        string? dockerExe = _dockerExe ?? FindDockerExe();
        if (dockerExe is null)
        {
            return "(Docker CLI not available)";
        }

        var res = await RunCommandAsync(dockerExe, $"logs --tail {tail} {ContainerName}", ct);
        var sb = new StringBuilder();
        if (!string.IsNullOrWhiteSpace(res.StdOut))
        {
            sb.AppendLine(res.StdOut.TrimEnd());
        }
        if (!string.IsNullOrWhiteSpace(res.StdErr))
        {
            sb.AppendLine(res.StdErr.TrimEnd());
        }

        string text = sb.ToString().Trim();
        return string.IsNullOrEmpty(text) ? "(No container logs yet)" : text;
    }

    public async Task StopAndRemoveContainerAsync()
    {
        if (Interlocked.CompareExchange(ref _containerStarted, 0, 1) == 0)
        {
            return;
        }
        if (Interlocked.Exchange(ref _cleanupDone, 1) == 1)
        {
            return;
        }

        string? dockerExe = _dockerExe ?? FindDockerExe();
        if (dockerExe is null)
        {
            return;
        }

        try
        {
            using var cts = new CancellationTokenSource(TimeSpan.FromSeconds(10));
            await RunCommandAsync(dockerExe, $"rm -f {ContainerName}", cts.Token);
        }
        catch
        {
            // Best-effort cleanup
        }
    }

    public void CleanupContainerBestEffort()
    {
        if (Interlocked.CompareExchange(ref _containerStarted, 0, 1) == 0)
        {
            return;
        }
        if (Interlocked.Exchange(ref _cleanupDone, 1) == 1)
        {
            return;
        }

        string? dockerExe = _dockerExe ?? FindDockerExe();
        if (dockerExe is null)
        {
            return;
        }

        try
        {
            using var p = Process.Start(new ProcessStartInfo
            {
                FileName = dockerExe,
                Arguments = $"rm -f {ContainerName}",
                UseShellExecute = false,
                CreateNoWindow = true,
                RedirectStandardOutput = true,
                RedirectStandardError = true
            });
            p?.WaitForExit(5000);
        }
        catch
        {
            // Best-effort cleanup during ProcessExit / SessionEnding
        }
    }

    private async Task<bool> IsContainerRunningAsync(CancellationToken ct)
    {
        string dockerExe = RequireDockerExe();
        var res = await RunCommandAsync(dockerExe, $"inspect --format \"{{{{.State.Running}}}}\" {ContainerName}", ct);
        return res.ExitCode == 0 && res.StdOut.Trim().Equals("true", StringComparison.OrdinalIgnoreCase);
    }

    private static async Task<(bool Ok, string Error)> CheckDockerInfoAsync(string dockerExe, CancellationToken ct)
    {
        using var timeoutCts = CancellationTokenSource.CreateLinkedTokenSource(ct);
        timeoutCts.CancelAfter(TimeSpan.FromSeconds(10));
        try
        {
            var res = await RunCommandAsync(dockerExe, "info --format \"{{.ServerVersion}}\"", timeoutCts.Token);
            return (res.ExitCode == 0, res.StdErr.Trim());
        }
        catch (OperationCanceledException) when (!ct.IsCancellationRequested)
        {
            return (false, "docker info timed out");
        }
    }

    private static int PickFreeLocalPort()
    {
        using var listener = new TcpListener(IPAddress.Loopback, 0);
        listener.Start();
        int port = ((IPEndPoint)listener.LocalEndpoint).Port;
        listener.Stop();
        return port;
    }

    private static string DigestOnly(string value)
    {
        if (string.IsNullOrWhiteSpace(value)) return "";
        int at = value.IndexOf('@');
        string digest = at >= 0 ? value[(at + 1)..] : value;
        return digest.Trim();
    }

    private string RequireDockerExe()
    {
        _dockerExe ??= FindDockerExe();
        if (_dockerExe is null)
        {
            throw new DockerNotInstalledException("Docker CLI (docker.exe) could not be found.");
        }
        return _dockerExe;
    }

    private static async Task<(int ExitCode, string StdOut, string StdErr)> RunCommandAsync(
        string fileName,
        string arguments,
        CancellationToken ct)
    {
        using var process = new Process
        {
            StartInfo = new ProcessStartInfo
            {
                FileName = fileName,
                Arguments = arguments,
                UseShellExecute = false,
                CreateNoWindow = true,
                RedirectStandardOutput = true,
                RedirectStandardError = true,
                StandardOutputEncoding = Encoding.UTF8,
                StandardErrorEncoding = Encoding.UTF8
            }
        };

        try
        {
            process.Start();
        }
        catch (Exception ex)
        {
            return (-1, "", ex.Message);
        }

        using var reg = ct.Register(() => TryKillProcess(process));

        Task<string> outTask = process.StandardOutput.ReadToEndAsync(ct);
        Task<string> errTask = process.StandardError.ReadToEndAsync(ct);

        await process.WaitForExitAsync(ct);
        string stdout = await outTask;
        string stderr = await errTask;

        return (process.ExitCode, stdout, stderr);
    }

    private static async Task<(int ExitCode, string StdOut, string StdErr)> RunCommandStreamingAsync(
        string fileName,
        string arguments,
        Action<string> onLine,
        CancellationToken ct)
    {
        using var process = new Process
        {
            StartInfo = new ProcessStartInfo
            {
                FileName = fileName,
                Arguments = arguments,
                UseShellExecute = false,
                CreateNoWindow = true,
                RedirectStandardOutput = true,
                RedirectStandardError = true,
                StandardOutputEncoding = Encoding.UTF8,
                StandardErrorEncoding = Encoding.UTF8
            }
        };

        var stdoutSb = new StringBuilder();
        var stderrSb = new StringBuilder();

        process.OutputDataReceived += (_, e) =>
        {
            if (e.Data is not null)
            {
                stdoutSb.AppendLine(e.Data);
                onLine(e.Data);
            }
        };

        process.ErrorDataReceived += (_, e) =>
        {
            if (e.Data is not null)
            {
                stderrSb.AppendLine(e.Data);
                onLine(e.Data);
            }
        };

        try
        {
            process.Start();
            process.BeginOutputReadLine();
            process.BeginErrorReadLine();
        }
        catch (Exception ex)
        {
            return (-1, "", ex.Message);
        }

        using var reg = ct.Register(() => TryKillProcess(process));

        await process.WaitForExitAsync(ct);
        return (process.ExitCode, stdoutSb.ToString(), stderrSb.ToString());
    }

    private static void TryKillProcess(Process process)
    {
        try
        {
            if (!process.HasExited)
            {
                process.Kill(entireProcessTree: true);
            }
        }
        catch
        {
            // Ignore race if process already exited
        }
    }
}
