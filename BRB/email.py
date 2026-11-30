import re
import smtplib
from email.mime.multipart import MIMEMultipart
from email.mime.text import MIMEText

from dominate.tags import br, div, html
from tabulate import tabulate

from BRB.logger import log
from BRB.misc import getVersion


def errorEmail(config, errTuple, msg):
    configCommit = config.get("Options", "configCommit", fallback="")
    msg = MIMEText(
        msg
        + f"\nError type: {errTuple[0]}\nError value: {errTuple[1]}\n{errTuple[2]}\n"
        + (f"\nConfig file commit: {configCommit}\n" if configCommit else "")
    )
    gitBin = config.get("software", "git", fallback="git")
    msg["Subject"] = f"[BigRedButton] [{getVersion('BRB', gitBin)}] Error"
    msg["From"] = config.get("Email", "fromAddress")
    msg["To"] = config.get("Email", "errorTo")

    s = smtplib.SMTP(config.get("Email", "host"))
    s.send_message(msg)
    s.quit()


def shortProject(project):
    """
    '4132_Yi_Oudelaar' (or 'Project_4132_Yi_Oudelaar') -> '4132'.
    Other values pass through.
    """
    m = re.match(r"(?:Project_)?(\d+)_", str(project))
    return m.group(1) if m else project


def shortGenome(org):
    """
    Parkour organism 'UCSC: H. sapiens (GRCh38)' -> 'GRCh38' (case kept).
    Values without parentheses pass through.
    """
    m = re.search(r"\(([^()]*)\)\s*$", str(org))
    return m.group(1) if m else org


def finishedEmail(config, msg):
    mailer = MIMEMultipart("alternative")
    gitBin = config.get("software", "git", fallback="git")
    mailer["Subject"] = (
        f"[BigRedButton] [{getVersion('BRB', gitBin)}] "
        f"{config.get('Options', 'runID')} processed"
    )
    mailer["From"] = config.get("Email", "fromAddress")

    # Create the table head
    _html = html()
    # Default recipient is finishedTo (bioinfocore)
    recipient = config.get("Email", "finishedTo")
    # Inform deepseq too if we have a sambaUpdate:
    if any(i[6] for i in msg):
        log.info("At least one sambaUpdate true in msg")
        # Only inform deepseq if no workflow failed, and no group was
        # skipped (a flowcell with a skipped group -- e.g. owned by a live
        # PID from another process -- was not actually fully processed this
        # pass, so deepSeq should not be told it's ready), and no Multiome
        # group needs attention (pairs waiting for another lane or unpaired).
        statuses = [i[4] for i in msg]
        if statuses.count("FAILED") == 0 and not any(
            str(s).startswith(("SKIPPED", "ATTENTION")) for s in statuses
        ):
            recipient = config.get("Email", "deepSeq")
            _html.add(
                div(
                    f"Post-processing is ready, Samba drive is updated for {[i[6] for i in msg].count(True)} project(s).",
                    br(),
                )
            )

    mailer["To"] = recipient
    # Table
    tabHead = [
        "Project",
        "organism",
        "analysisType",
        "workflow",
        "workflow_status",
        "parkour_status",
        "sambaUpdate",
        "reruns",
    ]
    configCommit = config.get("Options", "configCommit", fallback="")
    message = (
        _html.render()
        + "\n\n"
        + tabulate(
            [[shortProject(r[0]), shortGenome(r[1]), *r[2:]] for r in msg],
            tabHead,
            tablefmt="html",
            disable_numparse=True,
        )
        + (f"\n\n<p>Config file commit: {configCommit}</p>" if configCommit else "")
    )

    email = MIMEText(message, "html")
    mailer.attach(email)

    s = smtplib.SMTP(config.get("Email", "host"))

    s.sendmail(
        config.get("Email", "fromAddress"), recipient.split(","), mailer.as_string()
    )
    s.quit()
