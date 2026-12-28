# macOS desktop app

This native window wrapper keeps the existing FEM LAB pages and Python solution/PDF server. Its app bundle includes a
custom FEM LAB triangle-mesh icon (`AppIcon.icns`), drawn from `AppIconGenerator.m`. It starts the server on an
OS-selected loopback port, opens the 2D page in a WebKit window, and stops its own server when the app quits. The server
continues to bind only to `127.0.0.1`; no network interface is exposed. No third-party app framework is added.

## Folder layout

Keep the built app and checkout together:

```text
FEM LAB Desktop/
├── FEM LAB.app/
└── Project/                 # complete repository checkout
```

The app resolves `Project/` next to the bundle, so the containing folder can be moved as a unit.

## Build

On macOS with Xcode Command Line Tools and Python 3 plus `Project/requirements.txt` installed:

```sh
cd "FEM LAB Desktop/Project"
sh desktop/macos/build_app.sh "../FEM LAB.app"
```

Double-click `FEM LAB.app`. It opens the 2D heat page; the page links to the 1D steady and transient modules. Closing
the app stops only the Python process it started. If Python or SymPy is unavailable, the app reports a startup failure;
install the project requirements in the Python 3 environment available to Finder-launched applications.

This is an app window around the existing local web app, not a fully bundled offline installer. The 1D page still uses
its existing CDN-hosted MathJax/Three.js assets, and the application needs the repository and Python environment to
remain beside/available to it. The app does not use port 8000: its own server requests an ephemeral loopback port.
