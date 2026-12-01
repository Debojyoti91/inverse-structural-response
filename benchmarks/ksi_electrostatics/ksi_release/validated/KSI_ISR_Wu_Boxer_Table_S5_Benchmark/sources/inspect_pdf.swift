import AppKit
import PDFKit
let document = PDFDocument(url: URL(fileURLWithPath: CommandLine.arguments[1]))!
let selected = CommandLine.arguments.dropFirst(2).compactMap { Int($0) }
if selected.count == 0 {
    var output = ""
    for n in 1...document.pageCount {
        let page = document.page(at: n - 1)!
        output += "\n=== PDF PAGE \(n) [\(page.label ?? "")] ===\n" + (page.string ?? "")
    }
    print(output)
} else {
    for n in selected {
        let page = document.page(at: n-1)!
        let box = page.bounds(for: .mediaBox)
        let image = page.thumbnail(of: NSSize(width: box.width*2.0, height: box.height*2.0), for: .mediaBox)
        let bitmap = NSBitmapImageRep(data: image.tiffRepresentation!)!
        try bitmap.representation(using: .png, properties: [:])!.write(to: URL(fileURLWithPath: "\(CommandLine.arguments[1])-page-\(n).png"))
        print("=== PDF PAGE \(n) ===\n" + (page.string ?? ""))
    }
}
