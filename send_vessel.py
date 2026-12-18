"""
Email a vessel_N model to Sergei Revenko, CC Lev Selector.

The body is a greeting, vessel_N/summary_N.txt and the
signature. Attachments: vessel_N.zip (the whole directory,
zipped in memory) and vessel_N/vessel_N.pdf.
The Gmail app password is read from ~/.gpass.txt.

Usage:
  python send_vessel.py vessel_7          # preview only
  python send_vessel.py vessel_7 --send   # send the email
  python send_vessel.py --help            # show this help

Created: 2026-12-17
Last updated: 2026-12-18
"""
import argparse
import io
import smtplib
import zipfile
from email.message import EmailMessage
from pathlib import Path

ROOT = Path(__file__).resolve().parent
USER = "lev.selector@gmail.com"
EMAIL_TO = "Sergei Revenko <s_revenko@mail.ru>"
EMAIL_CC = "lev.selector@gmail.com"
SUBJECT = "Latest version of the artery model ({name})"

BODY = """Hello Sereja,

Here is the latest version {name}/ \
(see attached zip and PDF files)

{summary}

Warm Regards
Lev Selector, Ph.D.
"""


# --------------------------------------------------------------
def zip_model(model):
    """The model directory as zip bytes, without caches."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(model.rglob("*")):
            skip = ("__pycache__" in f.parts
                    or f.name == ".DS_Store")
            if f.is_file() and not skip:
                z.write(f, f.relative_to(model.parent))
    return buf.getvalue()


# --------------------------------------------------------------
def model_files(name):
    """Directory, summary and PDF of vessel_N, all present."""
    model = ROOT / name
    n = name.rsplit("_", 1)[-1]
    files = (model, model / f"summary_{n}.txt",
             model / f"{name}.pdf")
    for f in files:
        if not f.exists():
            raise SystemExit(f"Missing: {f}")
    return files


# --------------------------------------------------------------
def make_message(name):
    """Build the email with its body and two attachments."""
    model, summary, pdf = model_files(name)
    text = summary.read_text("utf-8").strip()
    msg = EmailMessage()
    msg["From"] = USER
    msg["To"] = EMAIL_TO
    msg["Cc"] = EMAIL_CC
    msg["Subject"] = SUBJECT.format(name=name)
    msg.set_content(BODY.format(name=name, summary=text))
    msg.add_attachment(zip_model(model), maintype="application",
                       subtype="zip", filename=f"{name}.zip")
    msg.add_attachment(pdf.read_bytes(), maintype="application",
                       subtype="pdf", filename=pdf.name)
    return msg


# --------------------------------------------------------------
def preview(msg):
    """Print headers, body and attachment sizes."""
    for key in ("From", "To", "Cc", "Subject"):
        print(f"{key}: {msg[key]}")
    print("\n" + msg.get_body().get_content())
    for part in msg.iter_attachments():
        size = len(part.get_content()) / 1e6
        print(f"Attachment: {part.get_filename()}, "
              f"{size:.1f} MB")


# --------------------------------------------------------------
def send(msg):
    """Send through Gmail."""
    password = (Path.home() / ".gpass.txt").read_text().strip()
    with smtplib.SMTP("smtp.gmail.com", 587) as session:
        session.starttls()
        session.login(USER, password)
        session.send_message(msg)


# --------------------------------------------------------------
def parse_args():
    """Command line options; -h and --help show the help."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("model", help="model directory, "
                        "e.g. vessel_7")
    parser.add_argument("--send", action="store_true",
                        help="send the email (default: preview)")
    return parser.parse_args()


# --------------------------------------------------------------
if __name__ == "__main__":
    args = parse_args()
    message = make_message(args.model.rstrip("/"))
    preview(message)
    if args.send:
        send(message)
        print("Sent")
    else:
        print("Preview only. Add --send to send the email.")
