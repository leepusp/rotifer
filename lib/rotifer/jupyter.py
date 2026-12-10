"""Interactive Jupyter session controls for ROTIFER."""

# Panel extracted from:
# https://github.com/leepusp/RotiferHackathon2026/
# blob/50a270e443aa82ea9c9bc0633bf7ecbfcc6e52a8/work/VirB4/VirB4.ipynb
#
# Original Hackathon panel retained.
# Changes are limited to module encapsulation, namespace access,
# and protection of authentication secrets.

__all__ = ["start_panel"]


def start_panel():
    """Display the original ROTIFER session control panel.

    Returns
    -------
    None
        Display the control widgets in the active notebook.

    Raises
    ------
    RuntimeError
        If called outside a Jupyter kernel.

    Notes
    -----
    The panel preserves the original Hackathon controls and
    the .rotifer session directory convention.

    Examples
    --------
    >>> import rotifer.jupyter
    >>> rotifer.jupyter.start_panel()  # doctest: +SKIP
    """
    import json
    import os
    from urllib.parse import urlsplit

    from IPython import get_ipython
    from IPython.display import display

    ipython = get_ipython()

    if ipython is None or not hasattr(ipython, "kernel"):
        raise RuntimeError("A Jupyter kernel is required.")

    import ipywidgets as widgets

    from rotifer.core import functions as rcf

    # Subroutines
    def new_id():
        from datetime import datetime
        return datetime.now().strftime("%Y%m%d%H%M%S")

    def new_session(widget):
        sesText.value = new_id()

    def get_session_path():
        from pathlib import Path
        return Path(".rotifer", sesText.value)

    def on_dropdown_change(change):
      if change['type'] == 'change' and change['name'] == 'value':
        sesText.value = change["new"]

    def show_who(widget):
        with output:
            try:
                output.clear_output()
                get_ipython().run_line_magic('who','')
            except Exception as e:
                print(f"ERROR: {type(e).__name__}: {e}")

    def show_logfile(widget):
        with output:
            try:
                output.clear_output()
                print("Session ID     :",sesText.value)
                get_ipython().run_line_magic('logstate','')
            except Exception as e:
                print(f"ERROR: {type(e).__name__}: {e}")

    def show_connection(widget):
        with output:
            try:
                output.clear_output()
                print(get_jupyter_server_list_output())
                print("\nThis kernel's connection info:")
                from ipykernel.connect import get_connection_info
                info = get_connection_info(unpack=True)
                public_fields = (
                    "transport", "ip", "shell_port",
                    "iopub_port", "stdin_port",
                    "control_port", "hb_port",
                )
                print(json.dumps({
                    key: info[key] for key in public_fields
                    if key in info
                }, indent=2))
            except Exception as e:
                print(f"ERROR: {type(e).__name__}: {e}")

    def clean_output(widget):
        with output:
            try:
                output.clear_output()
            except Exception as e:
                print(f"ERROR: {type(e).__name__}: {e}")

    def get_jupyter_server_list_output():
        server_loaders = []

        # Check for modern or legacy server utility packages
        try:
            from jupyter_server.serverapp import list_running_servers
            server_loaders.append(list_running_servers)
        except ImportError:
            pass
        try:
            from notebook.notebookapp import list_running_servers
            server_loaders.append(list_running_servers)
        except ImportError:
            pass

        active_servers = []
        for load_servers in server_loaders:
            for server in load_servers():
                base_url = server.get("url", "")
                parsed = urlsplit(base_url)
                base_url = parsed._replace(
                    netloc=parsed.netloc.rsplit("@", 1)[-1],
                    query="", fragment=""
                ).geturl()
                root_dir = server.get("root_dir", server.get("notebook_dir", "Unknown Directory"))

                # Format URL with token authentication key if it exists
                full_url = base_url

                active_servers.append(f"{full_url} :: {root_dir}")

        # Standard terminal layout mirroring the CLI tool
        if active_servers:
            output_text = "Currently running servers:\n" + "\n".join(active_servers)
        else:
            output_text = (
                "Currently running servers:\n"
                "No active standalone web servers found.\n"
                "(If you are using VS Code Native layout, it executes via direct Python subprocesses.)"
            )
        return output_text

    # Bind and show
    def display_panel():
        buttons = widgets.HBox([saveButton, clsButton, whoButton, logButton, connButton, initButton])
        display(buttons)
        buttons2 = widgets.HBox([sesText,sesCombo,newButton])
        display(buttons2)
        display(output)

    # Get data
    def get_saved_sessions():
        from pathlib import Path
        sessions = []
        if os.path.exists(".rotifer"):
            if os.path.isdir(".rotifer"):
                sessions = [ item for item in Path('.rotifer').iterdir() if item.is_dir() and (item / "session.dat").exists() ]
            else:
                print(".rotifer exists but it is not a directory!!!")
        sessions = [ item.name for item in sorted(sessions, key=lambda x: (x / "session.dat").stat().st_mtime, reverse=True) ]
        return sessions

    # Operate on data: load, save, etc
    def initialize(widget):
        with output:
            output.clear_output()  # Clean previous click
            try:
                sesdir = get_session_path()
                if not sesdir.exists():
                    print(f"Directory for session {sesText.value} created at {str(sesdir)}")
                    sesdir.mkdir(parents=True, exist_ok=True)
                if get_ipython().logger.logfile == None:
                    i = 0
                    logfile = sesdir / f"log.{i}.py"
                    while logfile.exists():
                        i = i + 1
                        logfile = sesdir / f"log.{i}.py"
                    get_ipython().run_line_magic('logstart',str(logfile))
                    del(logfile)
                rcf.restore_session(str(sesdir / "session"), namespace=ipython.user_ns)
                get_ipython().run_line_magic('who','')
            except Exception as e:
                print(f"ERROR: {type(e).__name__}: {e}")

    def save_session(widget):
        with output:
            try:
                output.clear_output()
                path = get_session_path()
                path.mkdir(parents=True, exist_ok=True)
                rcf.save_session(str(path / "session"), namespace=ipython.user_ns)
                sesCombo.options = get_saved_sessions()
                sesCombo.value = sesText.value
                print(f"Session saved!")
            except Exception as e:
                print(f"ERROR: {type(e).__name__}: {e}")

    # Initialization before UI generation
    _saved_sessions = get_saved_sessions()
    _ROTIFER_SESSION_ID = ipython.user_ns.setdefault(
        "_ROTIFER_SESSION_ID", new_id()
    )

    # IPython widgets: create
    output = widgets.Output()
    newButton = widgets.Button(
        description="New session",
        button_style="success",
        icon="plus",
        tooltip="Create a new session"
    )
    initButton = widgets.Button(
        description="Reload",
        button_style="success",
        icon="refresh",
        tooltip="Replace data in memory with the last saved session"
    )
    saveButton = widgets.Button(
        description="Save",
        button_style="success",
        icon="floppy-o",
        tooltip="Save current session data"
    )
    whoButton  = widgets.Button(
        description="List",
        button_style="info",
        icon="list",
        tooltip="List variables, modules and functions"
    )
    logButton  = widgets.Button(
        description="Logstate",
        button_style="info",
        icon="history",
        tooltip="Show logging file name and info"
    )
    connButton = widgets.Button(
        description="Connection",
        button_style="info",
        icon="server",
        tooltip="List Jupyter servers without authentication secrets"
    )
    clsButton  = widgets.Button(
        description="Clear",
        button_style="info",
        icon="circle-thin",
        tooltip="Clear output"
    )
    sesCombo = widgets.Dropdown(
        options=_saved_sessions,
        description='Saved sessions:',
        disabled=False,
        style={'description_width': 'initial'},
        icon="check"
    )
    sesText = widgets.Text(
        placeholder='Rename current session',
        description='Session ID:',
        value=_saved_sessions[0] if len(_saved_sessions) > 0 else _ROTIFER_SESSION_ID,
        disabled=False
    )

    # Connect callbacks
    newButton.on_click(new_session)
    initButton.on_click(initialize)
    saveButton.on_click(save_session)
    whoButton.on_click(show_who)
    logButton.on_click(show_logfile)
    connButton.on_click(show_connection)
    clsButton.on_click(clean_output)

    # Attach the observer to the dropdown
    sesCombo.observe(on_dropdown_change, names='value')

    # Main
    display_panel()
