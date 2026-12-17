"""
Email the vessel_6 model to Sergei Revenko, CC Lev Selector.

The body is a greeting, vessel_6/summary_6.txt and the
signature. Attachments: vessel_6.zip (the whole directory,
zipped in memory) and vessel_6.pdf.
The Gmail app password is read from ~/.gpass.txt.

Usage:
  python send_vessel_6.py           # preview, sends nothing
  python send_vessel_6.py --send    # send the email
  python send_vessel_6.py --help    # show this help

Created: 2026-12-17
Last updated: 2026-12-17
"""
import argparse
import io
import smtplib
import zipfile
from email.message import EmailMessage
from pathlib import Path

MODEL = Path(__file__).resolve().parent / "vessel_6"
USER = "lev.selector@gmail.com"
EMAIL_TO = "Sergei Revenko <s_revenko@mail.ru>"
EMAIL_CC = "lev.selector@gmail.com"
SUBJECT = "Latest version of the artery model (vessel_6)"

BODY = """Hello Sereja,

Here is the latest version vessel_6/ (see attached zip and PDF files)

{summary}

Warm Regards
Lev Selector, Ph.D.
"""


# --------------------------------------------------------------
def zip_model():
    """The vessel_6 directory as zip bytes, without caches."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(MODEL.rglob("*")):
            skip = ("__pycache__" in f.parts
                    or f.name == ".DS_Store")
            if f.is_file() and not skip:
                z.write(f, f.relative_to(MODEL.parent))
    return buf.getvalue()


# --------------------------------------------------------------
def make_message():
    """Build the email with its body and two attachments."""
    summary = (MODEL / "summary_6.txt").read_text("utf-8")
    msg = EmailMessage()
    msg["From"] = USER
    msg["To"] = EMAIL_TO
    msg["Cc"] = EMAIL_CC
    msg["Subject"] = SUBJECT
    msg.set_content(BODY.format(summary=summary.strip()))
    msg.add_attachment(zip_model(), maintype="application",
                       subtype="zip", filename="vessel_6.zip")
    msg.add_attachment((MODEL / "vessel_6.pdf").read_bytes(),
                       maintype="application", subtype="pdf",
                       filename="vessel_6.pdf")
    return msg


# --------------------------------------------------------------
def preview(msg):
    """Print headers, body and attachment sizes."""
    for key in ("From", "To", "Cc", "Subject"):
        print(f"{key}: {msg[key]}")
    print("\n" + msg.get_body().get_content())
    for part in msg.iter_attachments():
        size = len(part.get_content()) / 1e6
        print(f"Attachment: {part.get_filename()}, {size:.1f} MB")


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
    parser.add_argument("--send", action="store_true",
                        help="send the email (default: preview)")
    return parser.parse_args()


# --------------------------------------------------------------
if __name__ == "__main__":
    args = parse_args()
    message = make_message()
    preview(message)
    if args.send:
        send(message)
        print("Sent")
    else:
        print("Preview only. Add --send to send the email.")
