BarcodeID v1.0 for Windows (64-bit)
===================================

BarcodeID identifies fungi from ITS sequences. It needs no network; your sequences are analysed on this computer.
BarcodeID carries its own Python; nothing else needs to be installed.

Open BarcodeID
- Installed with BarcodeID-v1.0-Setup.exe: click BarcodeID in the Start menu or on the Desktop. The installation folder
  is chosen at the first installation (by default %LOCALAPPDATA%\Programs\BarcodeID); to change it, uninstall
  BarcodeID and install it again (your results and databases are kept if you answer No when the uninstaller asks).
- From the zip BarcodeID-v1.0-windows-x64.zip: unzip it into a folder with a short path, such as Documents or
  C:\BarcodeID, then double-click BarcodeID.bat in the unzipped folder BarcodeID-v1.0-windows-x64.
BarcodeID opens in its own window: Microsoft Edge without tabs or address bar, or Google Chrome in the same way
when Edge cannot show it. The first start after unzipping takes longer; later starts take a few seconds.

Stop BarcodeID
Close the BarcodeID window. That stops BarcodeID entirely.
If neither Microsoft Edge nor Google Chrome can show that window, BarcodeID opens in your default web browser, and a
small window titled "BarcodeID" shows its address with two buttons: "Open BarcodeID" opens it in the browser again,
"Stop BarcodeID" stops it. Closing that small window also stops BarcodeID; closing the browser tab does not.

Windows warning on the first start
Windows may show "Windows protected your PC", because the file was downloaded from the internet and is not
signed. If you downloaded it from the Releases page of the BarcodeID repository, click "More info", then
"Run anyway". You can first compare its SHA-256 with the .sha256 file published beside it.

Where your data are kept
Results, the reference databases you build or load, and the logs are kept in the folder %LOCALAPPDATA%\BarcodeID
(type %LOCALAPPDATA% in the address bar of File Explorer to open it). BarcodeID writes nothing into its program
folder. The window uses its own browser profile, with sync and extensions turned off: %LOCALAPPDATA%\BarcodeID\edge
for Microsoft Edge, %LOCALAPPDATA%\BarcodeID\chrome for Google Chrome.
- Installed: uninstall BarcodeID in Settings > Apps > Installed apps. That removes the program, its browser profiles,
  its logs and its cached byte code, and asks whether to delete your results and reference databases as well.
- From the zip: to delete your data, close BarcodeID, then delete the folder %LOCALAPPDATA%\BarcodeID. Deleting
  the unzipped folder does not delete your data.

About the network
BarcodeID needs no network and itself opens no connection outside this computer; your sequences are analysed on
this computer. The BarcodeID window is provided by Microsoft Edge. Edge connects to Microsoft services on its own,
as it does every time it runs, and keeps the name of your Windows account in the separate Edge profile that
BarcodeID uses. When Google Chrome shows the window, Chrome connects to Google services on its own in the same way.
BarcodeID does not control this.

Good to know
- BarcodeID listens only on this computer (127.0.0.1), on the first free port from 8501 to 8510. Several BarcodeID
  windows can run at the same time.
- If BarcodeID cannot start, a message says why; the details are in %LOCALAPPDATA%\BarcodeID\logs.
- If you need help, send the file barcodeid.log from %LOCALAPPDATA%\BarcodeID\logs with your question.
- The app folder holds the program: Python, BarcodeID with its reference database, and the licences (LICENSE,
  THIRD_PARTY_LICENSES). The full source code, the tests and the documentation are in the BarcodeID repository.
