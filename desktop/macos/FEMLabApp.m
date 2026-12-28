#import <AppKit/AppKit.h>
#import <Foundation/Foundation.h>
#import <WebKit/WebKit.h>

// Neden: masaüstü penceresi mevcut arayüzü korur ve yalnız kendi başlattığı loopback sunucusunu yönetir.
@interface FEMLabApplication : NSObject <NSApplicationDelegate>
@property(nonatomic, strong) NSWindow *window;
@property(nonatomic, strong) WKWebView *webView;
@property(nonatomic, strong) NSTextField *status;
@property(nonatomic, strong) NSTask *server;
@property(nonatomic, strong) NSMutableString *outputBuffer;
@property(nonatomic, strong) NSTimer *startupTimer;
@end

@implementation FEMLabApplication

// Neden: uygulama açılırken tek pencerede durum alanını kurup Python sunucusunu başlatır.
- (void)applicationDidFinishLaunching:(NSNotification *)notification {
    self.outputBuffer = [NSMutableString string];
    NSView *content = [[NSView alloc] initWithFrame:NSMakeRect(0, 0, 1280, 820)];
    self.status = [NSTextField labelWithString:@"Starting FEM LAB…"];
    self.status.alignment = NSTextAlignmentCenter;
    self.status.font = [NSFont systemFontOfSize:15 weight:NSFontWeightMedium];
    self.webView = [[WKWebView alloc] initWithFrame:NSZeroRect];
    self.webView.translatesAutoresizingMaskIntoConstraints = NO;
    self.status.translatesAutoresizingMaskIntoConstraints = NO;
    [content addSubview:self.webView];
    [content addSubview:self.status];
    [NSLayoutConstraint activateConstraints:@[
        [self.webView.leadingAnchor constraintEqualToAnchor:content.leadingAnchor],
        [self.webView.trailingAnchor constraintEqualToAnchor:content.trailingAnchor],
        [self.webView.topAnchor constraintEqualToAnchor:content.topAnchor],
        [self.webView.bottomAnchor constraintEqualToAnchor:content.bottomAnchor],
        [self.status.centerXAnchor constraintEqualToAnchor:content.centerXAnchor],
        [self.status.centerYAnchor constraintEqualToAnchor:content.centerYAnchor]
    ]];
    self.window = [[NSWindow alloc] initWithContentRect:content.frame
        styleMask:(NSWindowStyleMaskTitled | NSWindowStyleMaskClosable | NSWindowStyleMaskMiniaturizable | NSWindowStyleMaskResizable)
        backing:NSBackingStoreBuffered defer:NO];
    self.window.title = @"FEM LAB · 2D Heat";
    self.window.contentView = content;
    self.window.minSize = NSMakeSize(720, 560);
    [self.window center];
    [self.window makeKeyAndOrderFront:nil];
    [NSApp activateIgnoringOtherApps:YES];
    [self startServer];
}

// Neden: uygulama ile yan yana duran Project klasörü taşınabilirliği korur ve ayrı kopya/kurulum mimarisi gerektirmez.
- (void)startServer {
    NSURL *appParent = [NSBundle.mainBundle.bundleURL URLByDeletingLastPathComponent];
    NSURL *project = [appParent URLByAppendingPathComponent:@"Project" isDirectory:YES];
    if (![NSFileManager.defaultManager fileExistsAtPath:[[project URLByAppendingPathComponent:@"server.py"] path]]) {
        [self showError:@"FEM LAB source folder missing"
            detail:@"Keep the Project folder beside FEM LAB.app; it must contain server.py."];
        return;
    }
    self.server = [[NSTask alloc] init];
    self.server.executableURL = [NSURL fileURLWithPath:@"/usr/bin/env"];
    self.server.arguments = @[@"python3", @"-u", @"server.py", @"--port", @"0"];
    self.server.currentDirectoryURL = project;
    NSMutableDictionary *environment = [NSProcessInfo.processInfo.environment mutableCopy];
    NSString *oldPath = environment[@"PATH"] ?: @"";
    environment[@"PATH"] = [@[@"/opt/homebrew/bin", @"/usr/local/bin", @"/Library/Developer/CommandLineTools/usr/bin", @"/usr/bin", @"/bin"] componentsJoinedByString:@":"]; 
    if (oldPath.length) environment[@"PATH"] = [NSString stringWithFormat:@"%@:%@", environment[@"PATH"], oldPath];
    self.server.environment = environment;
    NSPipe *pipe = [NSPipe pipe];
    self.server.standardOutput = pipe;
    self.server.standardError = pipe;
    __weak FEMLabApplication *weakSelf = self;
    pipe.fileHandleForReading.readabilityHandler = ^(NSFileHandle *handle) {
        NSData *data = handle.availableData;
        if (data.length == 0) return;
        NSString *chunk = [[NSString alloc] initWithData:data encoding:NSUTF8StringEncoding];
        if (!chunk) return;
        dispatch_async(dispatch_get_main_queue(), ^{ [weakSelf readServerOutput:chunk]; });
    };
    self.server.terminationHandler = ^(NSTask *task) {
        if (task.terminationStatus == 0) return;
        dispatch_async(dispatch_get_main_queue(), ^{
            [weakSelf showError:@"FEM LAB server stopped"
                detail:@"Check that Python 3 and the packages from requirements.txt are available."];
        });
    };
    NSError *error = nil;
    if (![self.server launchAndReturnError:&error]) {
        [self showError:@"FEM LAB could not start" detail:error.localizedDescription];
        return;
    }
    self.startupTimer = [NSTimer scheduledTimerWithTimeInterval:15 repeats:NO block:^(NSTimer *timer) {
        [weakSelf showError:@"FEM LAB took too long to start"
            detail:@"Python did not announce a local port within 15 seconds."];
    }];
}

// Neden: portu sunucunun kendi çıktısından alıp tahmin veya port taraması olmadan aynı sürece bağlanır.
- (void)readServerOutput:(NSString *)chunk {
    [self.outputBuffer appendString:chunk];
    NSRange newline;
    while ((newline = [self.outputBuffer rangeOfString:@"\n"]).location != NSNotFound) {
        NSString *line = [[self.outputBuffer substringToIndex:newline.location]
            stringByTrimmingCharactersInSet:NSCharacterSet.whitespaceAndNewlineCharacterSet];
        [self.outputBuffer deleteCharactersInRange:NSMakeRange(0, NSMaxRange(newline))];
        NSString *prefix = @"FEMLAB_PORT=";
        if (![line hasPrefix:prefix]) continue;
        NSInteger port = [[line substringFromIndex:prefix.length] integerValue];
        if (port < 1 || port > 65535) continue;
        [self.startupTimer invalidate];
        NSURL *url = [NSURL URLWithString:[NSString stringWithFormat:@"http://127.0.0.1:%ld/heat2d.html", (long)port]];
        [self.webView loadRequest:[NSURLRequest requestWithURL:url]];
        self.status.hidden = YES;
    }
}

// Neden: startup hataları app penceresinde görünür; kullanıcı terminal veya localhost adresi aramak zorunda kalmaz.
- (void)showError:(NSString *)title detail:(NSString *)detail {
    [self.startupTimer invalidate];
    self.status.hidden = NO;
    self.status.stringValue = title;
    NSAlert *alert = [[NSAlert alloc] init];
    alert.messageText = title;
    alert.informativeText = detail;
    alert.alertStyle = NSAlertStyleWarning;
    [alert addButtonWithTitle:@"OK"];
    [alert beginSheetModalForWindow:self.window completionHandler:nil];
}

// Neden: pencere kapanırken yalnızca bu uygulama örneğinin sunucusu durur ve port serbest kalır.
- (void)applicationWillTerminate:(NSNotification *)notification {
    [self.startupTimer invalidate];
    if (self.server.isRunning) [self.server terminate];
}

// Neden: son pencere kapanınca arka planda sunucu bırakmamak uygulamanın tek tık yaşam döngüsünü tamamlar.
- (BOOL)applicationShouldTerminateAfterLastWindowClosed:(NSApplication *)sender { return YES; }

@end

int main(void) {
    @autoreleasepool {
        NSApplication *application = NSApplication.sharedApplication;
        FEMLabApplication *delegate = [[FEMLabApplication alloc] init];
        application.delegate = delegate;
        [application setActivationPolicy:NSApplicationActivationPolicyRegular];
        [application run];
    }
    return 0;
}
