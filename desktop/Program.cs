using System.Diagnostics;
using System.Runtime.InteropServices;
using System.Windows.Forms;
using Microsoft.Web.WebView2.Core;
using Microsoft.Win32;

namespace BIOBIO.Desktop;

internal static class Program
{
    private const string SingleInstanceMutexName = @"Local\BIOBIO_Desktop_SingleInstance";
    private const string WebView2DownloadUrl = "https://go.microsoft.com/fwlink/p/?LinkId=2124703";

    private static DockerManager? _activeDockerManager;

    [DllImport("user32.dll")]
    private static extern bool SetForegroundWindow(IntPtr hWnd);

    [DllImport("user32.dll")]
    private static extern bool ShowWindow(IntPtr hWnd, int nCmdShow);

    private const int SW_RESTORE = 9;

    [STAThread]
    private static void Main()
    {
        ApplicationConfiguration.Initialize();

        using var mutex = new Mutex(initiallyOwned: true, SingleInstanceMutexName, out bool createdNew);
        if (!createdNew)
        {
            if (!TryFocusExistingInstance())
            {
                MessageBox.Show(
                    "BIOBIO is already running. Please check your taskbar.",
                    "BIOBIO Suite",
                    MessageBoxButtons.OK,
                    MessageBoxIcon.Information);
            }
            return;
        }

        if (!IsWebView2RuntimeAvailable())
        {
            ShowWebView2MissingDialog();
            return;
        }

        var dockerManager = new DockerManager();
        _activeDockerManager = dockerManager;

        AppDomain.CurrentDomain.ProcessExit += OnProcessExit;
        SystemEvents.SessionEnding += OnSessionEnding;

        try
        {
            Application.Run(new MainForm(dockerManager));
        }
        finally
        {
            SystemEvents.SessionEnding -= OnSessionEnding;
            AppDomain.CurrentDomain.ProcessExit -= OnProcessExit;
            dockerManager.CleanupContainerBestEffort();
        }
    }

    private static void OnProcessExit(object? sender, EventArgs e)
    {
        _activeDockerManager?.CleanupContainerBestEffort();
    }

    private static void OnSessionEnding(object? sender, SessionEndingEventArgs e)
    {
        _activeDockerManager?.CleanupContainerBestEffort();
    }

    private static bool IsWebView2RuntimeAvailable()
    {
        try
        {
            string version = CoreWebView2Environment.GetAvailableBrowserVersionString();
            return !string.IsNullOrWhiteSpace(version);
        }
        catch
        {
            return false;
        }
    }

    private static void ShowWebView2MissingDialog()
    {
        var downloadBtn = new TaskDialogButton("Download WebView2 Runtime");
        var closeBtn = new TaskDialogButton("Close");

        var page = new TaskDialogPage
        {
            Caption = "BIOBIO — WebView2 Runtime Required",
            Heading = "Microsoft Edge WebView2 Runtime is missing",
            Text = "BIOBIO uses the built-in Windows WebView2 Runtime to display its native desktop interface.\n\n" +
                   "Click below to download and install the official Microsoft Evergreen WebView2 Runtime, then reopen BIOBIO.exe.",
            Icon = TaskDialogIcon.Information,
            Buttons = { downloadBtn, closeBtn },
            DefaultButton = downloadBtn
        };

        TaskDialogButton result = TaskDialog.ShowDialog(page);
        if (result == downloadBtn)
        {
            try
            {
                Process.Start(new ProcessStartInfo
                {
                    FileName = WebView2DownloadUrl,
                    UseShellExecute = true
                });
            }
            catch
            {
                // Ignore
            }
        }
    }

    private static bool TryFocusExistingInstance()
    {
        try
        {
            using var current = Process.GetCurrentProcess();
            foreach (var proc in Process.GetProcessesByName(current.ProcessName))
            {
                if (proc.Id == current.Id) continue;
                if (proc.MainWindowHandle != IntPtr.Zero)
                {
                    ShowWindow(proc.MainWindowHandle, SW_RESTORE);
                    SetForegroundWindow(proc.MainWindowHandle);
                    return true;
                }
            }
        }
        catch
        {
            // Ignore
        }
        return false;
    }
}
