using System.Diagnostics;
using System.Drawing;
using System.Windows.Forms;
using Microsoft.Web.WebView2.Core;
using Microsoft.Web.WebView2.WinForms;

namespace BIOBIO.Desktop;

public sealed class MainForm : Form
{
    private static readonly Color SlateBg = Color.FromArgb(15, 23, 42);       // #0F172A
    private static readonly Color SlateSurface = Color.FromArgb(30, 41, 59);  // #1E293B
    private static readonly Color SlateBorder = Color.FromArgb(51, 65, 85);   // #334155
    private static readonly Color SkyAccent = Color.FromArgb(56, 189, 248);   // #38BDF8
    private static readonly Color TextPrimary = Color.FromArgb(241, 245, 249);
    private static readonly Color TextMuted = Color.FromArgb(148, 163, 184);

    private readonly DockerManager _docker;
    private readonly CancellationTokenSource _startupCts = new();

    // Splash UI
    private readonly Panel _splashPanel;
    private readonly Label _splashStatusLabel;
    private readonly Label _splashDetailLabel;
    private readonly ProgressBar _splashProgress;
    private readonly Button _cancelButton;

    // Main Workspace UI
    private readonly Panel _toolbarPanel;
    private readonly Label _engineStatusLabel;
    private readonly WebView2 _webView;

    private string? _appBaseUrl;
    private bool _isShuttingDown;

    public MainForm(DockerManager docker)
    {
        _docker = docker;

        Text = "BIOBIO — Molecular Docking & MD Suite";
        BackColor = SlateBg;
        ForeColor = TextPrimary;
        StartPosition = FormStartPosition.CenterScreen;
        FormBorderStyle = FormBorderStyle.None;
        Size = new Size(580, 270);

        // --- Splash Panel ---
        _splashPanel = new Panel
        {
            Dock = DockStyle.Fill,
            BackColor = SlateBg,
            Padding = new Padding(28, 24, 28, 20)
        };
        _splashPanel.Paint += (_, e) =>
        {
            using var pen = new Pen(SlateBorder, 1);
            e.Graphics.DrawRectangle(pen, 0, 0, _splashPanel.Width - 1, _splashPanel.Height - 1);
        };

        var titleLabel = new Label
        {
            Text = "BIOBIO — Molecular Docking & MD Suite",
            ForeColor = SkyAccent,
            Font = new Font("Segoe UI", 14f, FontStyle.Bold),
            AutoSize = false,
            Dock = DockStyle.Top,
            Height = 36,
            TextAlign = ContentAlignment.MiddleCenter
        };

        var subtitleLabel = new Label
        {
            Text = "GROMACS  •  AutoDock Vina  •  ACPYPE",
            ForeColor = TextMuted,
            Font = new Font("Segoe UI", 9f, FontStyle.Regular),
            AutoSize = false,
            Dock = DockStyle.Top,
            Height = 22,
            TextAlign = ContentAlignment.MiddleCenter
        };

        _splashStatusLabel = new Label
        {
            Text = "Initializing simulation environment...",
            ForeColor = TextPrimary,
            Font = new Font("Segoe UI", 10.5f, FontStyle.Regular),
            AutoSize = false,
            Dock = DockStyle.Top,
            Height = 34,
            Padding = new Padding(0, 10, 0, 0),
            TextAlign = ContentAlignment.MiddleCenter
        };

        _splashDetailLabel = new Label
        {
            Text = "Preparing Docker engine and local workspace",
            ForeColor = TextMuted,
            Font = new Font("Segoe UI", 8.75f, FontStyle.Regular),
            AutoSize = false,
            Dock = DockStyle.Top,
            Height = 38,
            TextAlign = ContentAlignment.TopCenter
        };

        var progressHolder = new Panel
        {
            Dock = DockStyle.Top,
            Height = 26,
            Padding = new Padding(24, 6, 24, 6),
            BackColor = SlateBg
        };

        _splashProgress = new ProgressBar
        {
            Dock = DockStyle.Fill,
            Style = ProgressBarStyle.Marquee,
            MarqueeAnimationSpeed = 28
        };
        progressHolder.Controls.Add(_splashProgress);

        var buttonHolder = new Panel
        {
            Dock = DockStyle.Bottom,
            Height = 40,
            BackColor = SlateBg
        };

        _cancelButton = new Button
        {
            Text = "Cancel",
            Width = 100,
            Height = 32,
            FlatStyle = FlatStyle.Flat,
            BackColor = SlateSurface,
            ForeColor = TextPrimary,
            Font = new Font("Segoe UI", 9f, FontStyle.Regular),
            Cursor = Cursors.Hand,
            Anchor = AnchorStyles.None
        };
        _cancelButton.FlatAppearance.BorderColor = SlateBorder;
        _cancelButton.FlatAppearance.BorderSize = 1;
        _cancelButton.Click += (_, _) =>
        {
            _cancelButton.Enabled = false;
            _splashStatusLabel.Text = "Cancelling...";
            _startupCts.Cancel();
        };
        buttonHolder.Resize += (_, _) =>
        {
            _cancelButton.Location = new Point(
                (buttonHolder.Width - _cancelButton.Width) / 2,
                (buttonHolder.Height - _cancelButton.Height) / 2);
        };
        buttonHolder.Controls.Add(_cancelButton);

        // Add in reverse Dock.Top order so Dock layout stacks top-to-bottom cleanly
        _splashPanel.Controls.Add(buttonHolder);
        _splashPanel.Controls.Add(progressHolder);
        _splashPanel.Controls.Add(_splashDetailLabel);
        _splashPanel.Controls.Add(_splashStatusLabel);
        _splashPanel.Controls.Add(subtitleLabel);
        _splashPanel.Controls.Add(titleLabel);

        // --- Compact Dark Top Toolbar (shown after startup) ---
        _toolbarPanel = new Panel
        {
            Dock = DockStyle.Top,
            Height = 34,
            BackColor = SlateBg,
            Visible = false,
            Padding = new Padding(10, 4, 10, 4)
        };
        _toolbarPanel.Paint += (_, e) =>
        {
            using var pen = new Pen(SlateSurface, 1);
            e.Graphics.DrawLine(pen, 0, _toolbarPanel.Height - 1, _toolbarPanel.Width, _toolbarPanel.Height - 1);
        };

        var brandLabel = new Label
        {
            Text = "BIOBIO",
            ForeColor = SkyAccent,
            Font = new Font("Segoe UI", 9.5f, FontStyle.Bold),
            AutoSize = true,
            Dock = DockStyle.Left,
            TextAlign = ContentAlignment.MiddleLeft,
            Padding = new Padding(2, 4, 10, 0)
        };

        _engineStatusLabel = new Label
        {
            Text = "Engine Running",
            ForeColor = TextMuted,
            Font = new Font("Segoe UI", 8.5f, FontStyle.Regular),
            AutoSize = true,
            Dock = DockStyle.Left,
            TextAlign = ContentAlignment.MiddleLeft,
            Padding = new Padding(0, 5, 0, 0)
        };

        var rightButtons = new FlowLayoutPanel
        {
            Dock = DockStyle.Right,
            AutoSize = true,
            FlowDirection = FlowDirection.LeftToRight,
            WrapContents = false,
            BackColor = SlateBg,
            Margin = new Padding(0),
            Padding = new Padding(0)
        };

        var resultsBtn = CreateToolbarButton("Results Folder");
        resultsBtn.Click += (_, _) => OpenResultsFolder();

        var logsBtn = CreateToolbarButton("Engine Logs");
        logsBtn.Click += (_, _) =>
        {
            using var dlg = new LogsDialog(_docker);
            dlg.ShowDialog(this);
        };

        var reloadBtn = CreateToolbarButton("Reload");
        reloadBtn.Click += (_, _) => _webView?.CoreWebView2?.Reload();

        rightButtons.Controls.Add(resultsBtn);
        rightButtons.Controls.Add(logsBtn);
        rightButtons.Controls.Add(reloadBtn);

        _toolbarPanel.Controls.Add(rightButtons);
        _toolbarPanel.Controls.Add(_engineStatusLabel);
        _toolbarPanel.Controls.Add(brandLabel);

        // --- Embedded WebView2 ---
        _webView = new WebView2
        {
            Dock = DockStyle.Fill,
            Visible = false,
            DefaultBackgroundColor = SlateBg
        };

        Controls.Add(_webView);
        Controls.Add(_toolbarPanel);
        Controls.Add(_splashPanel);

        Shown += async (_, _) => await StartupAsync();
        FormClosing += OnFormClosing;
    }

    private async Task StartupAsync()
    {
        var progress = new Progress<(string Status, string Detail)>(update =>
        {
            if (IsDisposed) return;
            _splashStatusLabel.Text = update.Status;
            _splashDetailLabel.Text = update.Detail;
        });

        try
        {
            CancellationToken ct = _startupCts.Token;

            await _docker.EnsureEngineRunningAsync(progress, ct);
            await _docker.EnsureImagePresentAsync(progress, ct);

            var (digestOk, digestDetail) = await _docker.VerifyPinnedImageAsync(ct);
            if (!digestOk)
            {
                MessageBox.Show(
                    this,
                    "BIOBIO container image digest verification failed.\n" +
                    "This indicates that the image has been modified or the tag was redirected; execution is blocked.\n\n" +
                    digestDetail,
                    "BIOBIO — Security Verification",
                    MessageBoxButtons.OK,
                    MessageBoxIcon.Error);
                Close();
                return;
            }

            int port = await _docker.StartContainerAsync(progress, ct);
            _appBaseUrl = $"http://127.0.0.1:{port}";

            await _docker.WaitForAppReadyAsync(port, progress, ct);

            ((IProgress<(string, string)>)progress).Report(("Opening BIOBIO workspace...", "Initializing native WebView2 window"));
            await InitializeWebViewAsync(_appBaseUrl);

            TransitionToWorkspace(port);
        }
        catch (OperationCanceledException)
        {
            await _docker.StopAndRemoveContainerAsync();
            Close();
        }
        catch (DockerNotInstalledException ex)
        {
            ShowDockerInstallDialog(ex.Message);
            Close();
        }
        catch (ContainerStartupException ex)
        {
            await _docker.StopAndRemoveContainerAsync();
            string logSnippet = ex.ContainerLogs.Length > 2500
                ? ex.ContainerLogs[^2500..]
                : ex.ContainerLogs;

            MessageBox.Show(
                this,
                $"{ex.Message}\n\nRecent container logs:\n{logSnippet}",
                "BIOBIO — Engine Startup Error",
                MessageBoxButtons.OK,
                MessageBoxIcon.Error);
            Close();
        }
        catch (Exception ex)
        {
            await _docker.StopAndRemoveContainerAsync();
            MessageBox.Show(
                this,
                $"BIOBIO could not start:\n\n{ex.Message}",
                "BIOBIO — Startup Error",
                MessageBoxButtons.OK,
                MessageBoxIcon.Error);
            Close();
        }
    }

    private async Task InitializeWebViewAsync(string url)
    {
        string userDataFolder = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "BIOBIO",
            "WebView2");
        Directory.CreateDirectory(userDataFolder);

        var env = await CoreWebView2Environment.CreateAsync(
            browserExecutableFolder: null,
            userDataFolder: userDataFolder,
            options: null);

        await _webView.EnsureCoreWebView2Async(env);

        CoreWebView2 core = _webView.CoreWebView2;
        core.Settings.AreDefaultContextMenusEnabled = true;
        core.Settings.AreDevToolsEnabled = true;
        core.Settings.IsStatusBarEnabled = false;
        core.DefaultDownloadDialogCornerAlignment = CoreWebView2DefaultDownloadDialogCornerAlignment.TopRight;

        core.NewWindowRequested += (_, e) =>
        {
            if (string.IsNullOrWhiteSpace(e.Uri)) return;

            if (_appBaseUrl is not null && IsLocalAppUri(e.Uri, _appBaseUrl))
            {
                e.Handled = true;
                core.Navigate(e.Uri);
            }
            else
            {
                e.Handled = true;
                OpenExternalUrl(e.Uri);
            }
        };

        var navCompleted = new TaskCompletionSource<bool>(TaskCreationOptions.RunContinuationsAsynchronously);
        void OnNavCompleted(object? sender, CoreWebView2NavigationCompletedEventArgs args)
        {
            core.NavigationCompleted -= OnNavCompleted;
            navCompleted.TrySetResult(args.IsSuccess);
        }

        core.NavigationCompleted += OnNavCompleted;
        core.Navigate(url);

        // Wait briefly for initial page load so the transition is smooth (max 5s)
        await Task.WhenAny(navCompleted.Task, Task.Delay(5000));
    }

    private void TransitionToWorkspace(int port)
    {
        SuspendLayout();

        _splashPanel.Visible = false;
        _toolbarPanel.Visible = true;
        _webView.Visible = true;
        _engineStatusLabel.Text = $"Engine Ready (127.0.0.1:{port})";

        FormBorderStyle = FormBorderStyle.Sizable;
        MinimumSize = new Size(1024, 700);

        Rectangle workArea = Screen.FromControl(this).WorkingArea;
        int targetW = Math.Min(1440, workArea.Width - 40);
        int targetH = Math.Min(920, workArea.Height - 40);
        targetW = Math.Max(targetW, Math.Min(1024, workArea.Width));
        targetH = Math.Max(targetH, Math.Min(700, workArea.Height));

        Size = new Size(targetW, targetH);
        Location = new Point(
            workArea.Left + (workArea.Width - targetW) / 2,
            workArea.Top + (workArea.Height - targetH) / 2);

        ResumeLayout(true);
        Activate();
    }

    private async void OnFormClosing(object? sender, FormClosingEventArgs e)
    {
        if (_isShuttingDown)
        {
            return;
        }

        _isShuttingDown = true;
        _startupCts.Cancel();

        // Ensure container is stopped cleanly before the window exits
        e.Cancel = true;
        Text = "BIOBIO — Shutting down simulation engine...";
        _engineStatusLabel.Text = "Shutting down...";
        UseWaitCursor = true;

        try
        {
            await _docker.StopAndRemoveContainerAsync();
        }
        finally
        {
            UseWaitCursor = false;
            Close();
        }
    }

    private void OpenResultsFolder()
    {
        try
        {
            Directory.CreateDirectory(_docker.DataRootDir);
            Process.Start(new ProcessStartInfo
            {
                FileName = _docker.DataRootDir,
                UseShellExecute = true
            });
        }
        catch (Exception ex)
        {
            MessageBox.Show(this, $"Could not open results folder:\n{ex.Message}", "BIOBIO", MessageBoxButtons.OK, MessageBoxIcon.Warning);
        }
    }

    private void ShowDockerInstallDialog(string message)
    {
        var openDownloadBtn = new TaskDialogButton("Open Docker Desktop Download Page");
        var closeBtn = new TaskDialogButton("Close");

        var page = new TaskDialogPage
        {
            Caption = "BIOBIO — Docker Desktop Required",
            Heading = "Docker Desktop is needed once",
            Text = $"{message}\n\n1. Install Docker Desktop (one-time setup).\n2. Launch Docker Desktop.\n3. Double-click BIOBIO.exe again.",
            Icon = TaskDialogIcon.Information,
            Buttons = { openDownloadBtn, closeBtn },
            DefaultButton = openDownloadBtn
        };

        TaskDialogButton result = TaskDialog.ShowDialog(this, page);
        if (result == openDownloadBtn)
        {
            OpenExternalUrl(DockerManager.DockerDownloadUrl);
        }
    }

    private static bool IsLocalAppUri(string uriString, string appBaseUrl)
    {
        if (!Uri.TryCreate(uriString, UriKind.Absolute, out Uri? target)) return false;
        if (!Uri.TryCreate(appBaseUrl, UriKind.Absolute, out Uri? appBase)) return false;

        return target.Port == appBase.Port &&
               (target.Host.Equals("127.0.0.1", StringComparison.OrdinalIgnoreCase) ||
                target.Host.Equals("localhost", StringComparison.OrdinalIgnoreCase));
    }

    private static void OpenExternalUrl(string url)
    {
        try
        {
            Process.Start(new ProcessStartInfo
            {
                FileName = url,
                UseShellExecute = true
            });
        }
        catch
        {
            // Ignore shell launch errors
        }
    }

    private static Button CreateToolbarButton(string text)
    {
        var btn = new Button
        {
            Text = text,
            AutoSize = true,
            Height = 24,
            FlatStyle = FlatStyle.Flat,
            BackColor = SlateSurface,
            ForeColor = TextPrimary,
            Font = new Font("Segoe UI", 8.5f, FontStyle.Regular),
            Padding = new Padding(6, 0, 6, 0),
            Margin = new Padding(6, 1, 0, 0),
            Cursor = Cursors.Hand
        };
        btn.FlatAppearance.BorderColor = SlateBorder;
        btn.FlatAppearance.BorderSize = 1;
        return btn;
    }
}
