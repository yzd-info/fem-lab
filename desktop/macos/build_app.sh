#!/bin/sh
set -eu

APP_PATH=${1:?Usage: build_app.sh "/path/to/FEM LAB.app"}
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
APP_PARENT=$(dirname -- "$APP_PATH")

if [ ! -f "$APP_PARENT/Project/server.py" ]; then
  echo "Expected the project checkout at: $APP_PARENT/Project" >&2
  exit 1
fi
if [ -e "$APP_PATH" ]; then
  echo "Refusing to replace an existing app: $APP_PATH" >&2
  exit 1
fi

mkdir -p "$APP_PATH/Contents/MacOS" "$APP_PATH/Contents/Resources"
cat > "$APP_PATH/Contents/Info.plist" <<'PLIST'
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
  <key>CFBundleName</key><string>FEM LAB</string>
  <key>CFBundleDisplayName</key><string>FEM LAB</string>
  <key>CFBundleIdentifier</key><string>com.yzd.femlab.desktop</string>
  <key>CFBundleExecutable</key><string>FEMLAB</string>
  <key>CFBundleIconFile</key><string>AppIcon</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleVersion</key><string>1</string>
  <key>CFBundleShortVersionString</key><string>0.1</string>
  <key>NSPrincipalClass</key><string>NSApplication</string>
  <key>NSAppTransportSecurity</key><dict><key>NSAllowsLocalNetworking</key><true/></dict>
</dict></plist>
PLIST
printf 'APPL????' > "$APP_PATH/Contents/PkgInfo"

clang -fobjc-arc -framework AppKit -framework WebKit "$SCRIPT_DIR/FEMLabApp.m" -o "$APP_PATH/Contents/MacOS/FEMLAB"
cp "$SCRIPT_DIR/AppIcon.icns" "$APP_PATH/Contents/Resources/AppIcon.icns"
/usr/bin/codesign --force --deep --sign - "$APP_PATH"
echo "Built $APP_PATH"
echo "The app expects the FEM LAB source checkout in the sibling Project folder."
echo "Python 3 with the packages from Project/requirements.txt must be available."
