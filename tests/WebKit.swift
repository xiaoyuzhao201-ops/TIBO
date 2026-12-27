// macOS smoke test. Creates an off-screen, nonpersistent WKWebView for the local page.
import Cocoa
import WebKit

@main
@MainActor
final class Smoke: NSObject, WKNavigationDelegate {
    let web: WKWebView
    override init() {
        let config = WKWebViewConfiguration()
        config.websiteDataStore = .nonPersistent()
        web = WKWebView(frame: NSRect(x:0, y:0, width:1280, height:800),configuration:config)
        super.init()
        web.navigationDelegate = self
    }
    static func main() {
        let app = NSApplication.shared
        app.setActivationPolicy(.prohibited)
        let test = Smoke()
        let file = URL(fileURLWithPath: CommandLine.arguments[1])
        test.web.loadFileURL(file, allowingReadAccessTo: file)
        DispatchQueue.main.asyncAfter(deadline: .now()+25) {
            print("WKWebView timeout")
            exit(2)
        }
        withExtendedLifetime(test) { app.run() }
    }
    func webView(_ webView: WKWebView, didFail navigation: WKNavigation!, withError error: Error) {
        print(error)
        exit(1)
    }
    func webView(_ webView: WKWebView, didFinish navigation: WKNavigation!) {
        let script = """
        (()=>{
          const expect=(v,label)=>{if(!v)throw new Error(label)};
          const click=s=>document.querySelector(s).click();
          expect(document.querySelectorAll('.terminal').length===10,'tips');
          expect(document.querySelector('.plate').naturalWidth===441,'plate');
          click('[data-act="compare"]');
          expect(document.querySelector('dialog').innerText.includes('共享加倍'),'compare');
          click('.dismiss');
          click('nav [data-key="lab"]');
          expect(document.querySelectorAll('.variants button').length===2,'optima');
          click('[data-act="labSet"][data-key="none"]');
          expect(document.querySelectorAll('.variants button').length===1,'pruned');
          click('nav [data-key="tree"]');
          let el=document.querySelector('#treeSelect');
          el.value='pa14';el.dispatchEvent(new Event('change',{bubbles:true}));
          click('[data-act="axis"][data-key="time"]');
          expect(document.querySelector('.axisTop') && document.querySelectorAll('.terminal').length===14,'times');
          click('[data-act="lang"]');
          expect(document.documentElement.lang==='en','language');
          return 'WKWebView OK · 10 tips, plate, comparison, both optima counts, time axis, English';
        })()
        """
        webView.evaluateJavaScript(script) { value, error in
            if let error {print(error as NSError);exit(1)}
            print(value ?? "no value")
            exit(0)
        }
    }
}
