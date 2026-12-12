using System.Drawing;
using System.Windows.Forms;

namespace BIOBIO.Desktop;

public sealed class LogsDialog : Form
{
    private readonly DockerManager _docker;
    private readonly TextBox _logBox;
    private readonly Button _refreshBtn;
    private readonly Button _copyBtn;

    public LogsDialog(DockerManager docker)
    {
        _docker = docker;

        Text = "BIOBIO — Simulation Engine Logs";
        Size = new Size(860, 540);
        MinimumSize = new Size(600, 360);
        StartPosition = FormStartPosition.CenterParent;
        BackColor = Color.FromArgb(15, 23, 42);
        ForeColor = Color.FromArgb(226, 232, 240);

        var topPanel = new FlowLayoutPanel
        {
            Dock = DockStyle.Top,
            Height = 42,
            BackColor = Color.FromArgb(15, 23, 42),
            Padding = new Padding(10, 6, 10, 6),
            FlowDirection = FlowDirection.LeftToRight
        };

        _refreshBtn = CreateButton("Refresh");
        _refreshBtn.Click += async (_, _) => await LoadLogsAsync();

        _copyBtn = CreateButton("Copy Logs");
        _copyBtn.Click += (_, _) =>
        {
            if (!string.IsNullOrEmpty(_logBox?.Text))
            {
                Clipboard.SetText(_logBox.Text);
            }
        };

        topPanel.Controls.Add(_refreshBtn);
        topPanel.Controls.Add(_copyBtn);

        _logBox = new TextBox
        {
            Dock = DockStyle.Fill,
            Multiline = true,
            ReadOnly = true,
            ScrollBars = ScrollBars.Both,
            WordWrap = false,
            BackColor = Color.FromArgb(2, 6, 23),
            ForeColor = Color.FromArgb(203, 213, 225),
            Font = new Font("Consolas", 9.5f, FontStyle.Regular),
            BorderStyle = BorderStyle.FixedSingle,
            Text = "Loading engine logs..."
        };

        Controls.Add(_logBox);
        Controls.Add(topPanel);

        Shown += async (_, _) => await LoadLogsAsync();
    }

    private async Task LoadLogsAsync()
    {
        _refreshBtn.Enabled = false;
        try
        {
            string logs = await _docker.GetContainerLogsAsync(300);
            _logBox.Text = logs.Replace("\r\n", "\n").Replace("\n", Environment.NewLine);
            _logBox.SelectionStart = _logBox.Text.Length;
            _logBox.ScrollToCaret();
        }
        catch (Exception ex)
        {
            _logBox.Text = $"Failed to fetch container logs: {ex.Message}";
        }
        finally
        {
            _refreshBtn.Enabled = true;
        }
    }

    private static Button CreateButton(string text)
    {
        var btn = new Button
        {
            Text = text,
            AutoSize = true,
            FlatStyle = FlatStyle.Flat,
            BackColor = Color.FromArgb(30, 41, 59),
            ForeColor = Color.FromArgb(226, 232, 240),
            Font = new Font("Segoe UI", 9f, FontStyle.Regular),
            Padding = new Padding(8, 2, 8, 2),
            Margin = new Padding(0, 0, 8, 0),
            Cursor = Cursors.Hand
        };
        btn.FlatAppearance.BorderColor = Color.FromArgb(51, 65, 85);
        btn.FlatAppearance.BorderSize = 1;
        return btn;
    }
}
