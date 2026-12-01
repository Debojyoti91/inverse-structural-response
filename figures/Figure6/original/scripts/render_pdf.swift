import Foundation
import AppKit
import PDFKit
let args=CommandLine.arguments
let doc=PDFDocument(url: URL(fileURLWithPath:args[1]))!
let page=doc.page(at:0)!
let bounds=page.bounds(for:.mediaBox)
let scale=200.0/72.0
let width=Int((bounds.width*scale).rounded()), height=Int((bounds.height*scale).rounded())
let space=CGColorSpaceCreateDeviceRGB()
let ctx=CGContext(data:nil,width:width,height:height,bitsPerComponent:8,bytesPerRow:width*4,space:space,bitmapInfo:CGImageAlphaInfo.premultipliedLast.rawValue)!
ctx.setFillColor(NSColor.white.cgColor);ctx.fill(CGRect(x:0,y:0,width:width,height:height))
ctx.scaleBy(x:scale,y:scale)
page.draw(with:.mediaBox,to:ctx)
let image=NSBitmapImageRep(cgImage:ctx.makeImage()!)
try image.representation(using:.png,properties:[:])!.write(to:URL(fileURLWithPath:args[2]))
print("PDF page in mm: \(bounds.width*25.4/72) x \(bounds.height*25.4/72); rendered \(width) x \(height)")
