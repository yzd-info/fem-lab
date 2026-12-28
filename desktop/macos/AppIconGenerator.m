#import <AppKit/AppKit.h>

// Neden: FEM LAB simgesi aynı T3 ağ fikrini macOS uygulama ikonunda da görünür kılar.
int main(int argc, const char *argv[]) {
    @autoreleasepool {
        if (argc != 2) return 2;
        const NSInteger size = 1024;
        NSBitmapImageRep *bitmap = [[NSBitmapImageRep alloc] initWithBitmapDataPlanes:NULL
            pixelsWide:size pixelsHigh:size bitsPerSample:8 samplesPerPixel:4 hasAlpha:YES
            isPlanar:NO colorSpaceName:NSDeviceRGBColorSpace bitmapFormat:0 bytesPerRow:0 bitsPerPixel:0];
        NSGraphicsContext *context = [NSGraphicsContext graphicsContextWithBitmapImageRep:bitmap];
        [NSGraphicsContext saveGraphicsState];
        [NSGraphicsContext setCurrentContext:context];
        context.imageInterpolation = NSImageInterpolationHigh;
        [[NSColor colorWithCalibratedRed:0.045 green:0.075 blue:0.13 alpha:1] setFill];
        [[NSBezierPath bezierPathWithRoundedRect:NSMakeRect(16, 16, 992, 992) xRadius:210 yRadius:210] fill];

        NSBezierPath *triangle = [NSBezierPath bezierPath];
        [triangle moveToPoint:NSMakePoint(512, 825)];
        [triangle lineToPoint:NSMakePoint(205, 250)];
        [triangle lineToPoint:NSMakePoint(819, 250)];
        [triangle closePath];
        NSArray *colors = @[
            [NSColor colorWithCalibratedRed:0.16 green:0.39 blue:0.76 alpha:1],
            [NSColor colorWithCalibratedRed:0.12 green:0.72 blue:0.65 alpha:1],
            [NSColor colorWithCalibratedRed:0.98 green:0.72 blue:0.25 alpha:1]
        ];
        NSGradient *heat = [[NSGradient alloc] initWithColors:colors];
        [NSGraphicsContext saveGraphicsState];
        [triangle addClip];
        [heat drawInRect:NSMakeRect(185, 230, 655, 620) angle:25];
        [NSGraphicsContext restoreGraphicsState];

        [[NSColor colorWithCalibratedWhite:1 alpha:0.9] setStroke];
        NSBezierPath *mesh = [NSBezierPath bezierPath];
        mesh.lineWidth = 8;
        NSMutableArray<NSArray<NSValue *> *> *layers = [NSMutableArray array];
        for (NSInteger row = 0; row <= 4; row++) {
            CGFloat y = 250 + row * 143.75, f = (y - 250) / 575;
            CGFloat left = 205 + f * 307, right = 819 - f * 307;
            NSInteger intervals = 4 - row;
            NSMutableArray<NSValue *> *points = [NSMutableArray array];
            for (NSInteger col = 0; col <= intervals; col++) {
                CGFloat x = intervals ? left + (right - left) * col / intervals : 512;
                [points addObject:[NSValue valueWithPoint:NSMakePoint(x, y)]];
            }
            [layers addObject:points];
            if (points.count > 1) {
                for (NSUInteger col = 0; col + 1 < points.count; col++) {
                    [mesh moveToPoint:points[col].pointValue]; [mesh lineToPoint:points[col + 1].pointValue];
                }
            }
        }
        for (NSUInteger row = 0; row + 1 < layers.count; row++) {
            NSArray<NSValue *> *lower = layers[row], *upper = layers[row + 1];
            for (NSUInteger col = 0; col < upper.count; col++) {
                [mesh moveToPoint:lower[col].pointValue]; [mesh lineToPoint:upper[col].pointValue];
                [mesh moveToPoint:lower[col + 1].pointValue]; [mesh lineToPoint:upper[col].pointValue];
            }
        }
        [mesh stroke];
        [triangle setLineWidth:15]; [triangle stroke];

        [[NSColor whiteColor] setFill];
        for (NSArray<NSValue *> *layer in layers) for (NSValue *value in layer) {
            NSPoint point = value.pointValue;
            [[NSBezierPath bezierPathWithOvalInRect:NSMakeRect(point.x - 11, point.y - 11, 22, 22)] fill];
        }
        NSData *png = [bitmap representationUsingType:NSBitmapImageFileTypePNG properties:@{}];
        [png writeToFile:[NSString stringWithUTF8String:argv[1]] atomically:YES];
        [NSGraphicsContext restoreGraphicsState];
    }
    return 0;
}
